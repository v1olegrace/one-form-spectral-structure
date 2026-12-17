"""Gates of the numerical two-loop engine o4_two_loop_numeric (O4/O5).

Subcommands (each appends its record to output/data/o4_two_loop_numeric.json):

  bconfig       O5: J4, J6 at the B configuration (one and two loops) by Cauchy-FFT
  pointchecks   one-loop tensor against three_photon_amplitude.box, Ward identities
                and the xi -> -xi, xi -> conj(xi) symmetries at an interior Dalitz point
  density       gate 1: one-loop density against density_full and c0, c1
  coefficients  gate 4: F5 Taylor coefficients s^4..s^7 from a circle |s| = r
  circle        gate 5: F5(s) on |s| = 3.6

Everything is floating point: NUMERICAL EVIDENCE.
"""
import os

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

if os.name == "nt":   # long runs share the machine: below-normal priority (inherited by the pool workers)
    import ctypes
    _k32 = ctypes.windll.kernel32
    _k32.GetCurrentProcess.restype = ctypes.c_void_p
    _k32.SetPriorityClass(ctypes.c_void_p(_k32.GetCurrentProcess()), 0x4000)

import argparse
import json
import sys
import time
from fractions import Fraction as Q

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import o4_two_loop_numeric as E  # noqa: E402

OUT = os.path.join(HERE, "..", "output", "data", "o4_two_loop_numeric.json")

B_MOMENTA = np.array([[4, 0, 0, 0], [-2, 0, 0, -2], [-1, 0, 0, 1], [-1, 0, 0, 1]]) / 4
B_POLS = [[0, 1, 0, 0], [0, 1, 0, 0], [0, 1, 1, 0], [0, 3, 8, 0]]
EXACT_B = {"J4_1": Q(34, 45), "J6_1": Q(113, 630), "J4_2": Q(311, 81), "J6_2": Q(30977, 25920)}

C0, C1, K0 = Q(17, 11664000), Q(67, 97977600), Q(1555, 153)
BVAL = Q(-30977, 25920)
K6 = Q(-20269, 160800) - Q(378, 67) * BVAL
EXACT_F5 = {4: C0 * K0, 5: C1 * (Q(85453, 16884) + K6), 6: Q(14416757, 4938071040000),
            7: Q(871632407627, 958183304601600000)}


def save(key, record):
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    data = {}
    if os.path.exists(OUT):
        with open(OUT) as f:
            data = json.load(f)
    data[key] = record
    with open(OUT, "w") as f:
        json.dump(data, f, indent=1, default=str)
    print("saved", key, "->", os.path.normpath(OUT), flush=True)


def cplx(z):
    z = complex(z)
    return [z.real, z.imag]


def grid(args):
    if getattr(args, "grid_name", ""):
        return make_grid(args.grid_name)
    split = (args.split_r, args.split_n) if getattr(args, "split_n", 0) else None
    return E.outer_grid(args.nr, args.na, args.na, 2 * args.na, scale=args.scale, split=split)


def xi_circle(R, nx):
    return R * np.exp(2j * np.pi * np.arange(nx) / nx)


def circle_values(cfg, R, nx, nodes, w, args, use_symmetry=True, loops=2):
    """J^(1), J^(2)_0 classes at xi_k = R e^{2 pi i k/nx}, k = 0..nx-1.

    With use_symmetry, only k = 0..nx/2 is integrated; the rest follows from
    J(conj xi) = conj J(xi), exact on the reflection-symmetric grid (checked in pointchecks).
    """
    xis = xi_circle(R, nx)
    idx = list(range(nx // 2 + 1)) if use_symmetry else list(range(nx))
    res = E.integrate_parallel(cfg, xis[idx], nodes, w, nu=args.nu, ntri=args.ntri, loops=loops)
    keys = ("one", "xi_d_one") + E.CLASSES
    full = {c: np.zeros((nx,) + cfg.npol, complex) for c in keys}
    for j, k in enumerate(idx):
        full["one"][k] = res["one"][j]
        full["xi_d_one"][k] = res["xi_d_one"][j]
        for c in E.CLASSES:
            full[c][k] = res["classes"][c][j]
    if use_symmetry:
        for k in range(nx // 2 + 1, nx):
            for c in keys:
                full[c][k] = np.conj(full[c][nx - k])
    full["minRe"] = res["minRe"]
    return full


def fft_coeffs(vals, R):
    nx = vals.shape[0]
    c = np.fft.fft(vals, axis=0) / nx
    return c / (R ** np.arange(nx)).reshape((nx,) + (1,) * (vals.ndim - 1))


def cmd_bconfig(args):
    cfg = E.Config(B_MOMENTA, B_POLS)
    nodes, w = grid(args)
    t0 = time.time()
    v = circle_values(cfg, args.R, args.nx, nodes, w, args, use_symmetry=not args.no_symmetry)
    dt = time.time() - t0
    one = fft_coeffs(v["one"].reshape(args.nx), args.R)
    cls = {c: fft_coeffs(v[c].reshape(args.nx), args.R) for c in E.CLASSES}
    two0 = sum(cls.values())
    n = np.arange(args.nx)
    two_os = two0 + (5 * n / 8) * one
    rec = {"grid": [args.nr, args.na, args.scale, len(w)], "nu": args.nu, "ntri": args.ntri,
           "R": args.R, "nx": args.nx, "seconds": dt, "minRe": v["minRe"],
           "J1": {int(k): cplx(one[k]) for k in range(9)},
           "J2_OS": {int(k): cplx(two_os[k]) for k in range(9)},
           "J2_classes_deg2": {c: cplx(cls[c][2]) for c in E.CLASSES},
           "J2_classes_deg4": {c: cplx(cls[c][4]) for c in E.CLASSES},
           "J2_classes_deg6": {c: cplx(cls[c][6]) for c in E.CLASSES}}
    for name, val in (("J4_1", one[4]), ("J6_1", one[6]), ("J4_2", two_os[4]), ("J6_2", two_os[6])):
        ex = float(EXACT_B[name])
        rec[name] = {"value": cplx(val), "exact": str(EXACT_B[name]), "rel_err": abs(val - ex) / abs(ex)}
        print(f"{name}: {val.real:.12f} {val.imag:+.1e}i  exact {ex:.12f}  rel err {abs(val - ex) / abs(ex):.2e}")
    print("degree-2 sum (must vanish):", abs(two0[2]), " odd max:", np.abs(two_os[1::2][:4]).max(),
          " time", round(dt, 1), "s  minRe", v["minRe"])
    rec["deg2_sum_abs"] = abs(two0[2])
    rec["odd_max_abs"] = float(np.abs(two_os[1::2][:4]).max())
    der = fft_coeffs(v["xi_d_one"].reshape(args.nx), args.R)
    rec["xi_d_one_check"] = float(np.abs(der[:9] - n[:9] * one[:9]).max())
    print("xi dJ1/dxi Taylor coefficients minus n J_n:", rec["xi_d_one_check"])
    save(f"bconfig_nr{args.nr}_na{args.na}_s{args.scale}_nu{args.nu}_ntri{args.ntri}_R{args.R}_nx{args.nx}", rec)


def dalitz_config(y, s1_pols=None):
    import three_photon_amplitude as tpa
    p, pols = tpa.decay_kinematics(1.0, tuple(y))
    return np.array(p), [np.array(x) for x in (s1_pols or pols)]


def box_tensor(p, pols, xi, feyn_n):
    import three_photon_amplitude as tpa
    pc = [xi * np.asarray(v, complex) for v in p]
    return tpa.box(pc, pols, tpa.simplex_rule(feyn_n), full=True)


def cmd_pointchecks(args):
    y = (0.21, 0.33, 0.46)
    p, pols = dalitz_config(y)
    cfg = E.Config(p, pols)
    nodes, w = grid(args)
    xis = [1.0, -1.0, 0.7 + 0.5j, 0.7 - 0.5j, -0.7 - 0.5j]
    t0 = time.time()
    res = E.integrate_parallel(cfg, xis, nodes, w, nu=args.nu, ntri=args.ntri)
    dt = time.time() - t0
    one = res["one"]
    two0 = sum(res["classes"].values())
    rec = {"y": y, "grid": [args.nr, args.na, args.scale, len(w)], "seconds_5xi_24pol": dt,
           "minRe": res["minRe"]}
    print("time for 5 xi with 24 polarizations:", round(dt, 1), "s; minRe", res["minRe"])
    # (a) one-loop tensor against box
    cmp = {}
    for i, xi in enumerate(xis):
        b_lo = box_tensor(p, pols, xi, args.feyn_n - 4)
        b_hi = box_tensor(p, pols, xi, args.feyn_n)
        cmp[str(xi)] = {"max_abs_diff": float(np.abs(one[i] - b_hi).max()),
                        "box_rule_change": float(np.abs(b_hi - b_lo).max()),
                        "max_abs_box": float(np.abs(b_hi).max()),
                        "xi_d_one_vs_box_fd": float(np.abs(res["xi_d_one"][i]
                                                           - box_with_derivative(p, pols, xi, args.feyn_n)[1]).max())}
        print("one-loop vs box at xi =", xi, cmp[str(xi)], flush=True)
    rec["one_loop_vs_box"] = cmp
    # (b) symmetries
    sym = {"even_one": float(np.abs(one[0] - one[1]).max()), "even_two": float(np.abs(two0[0] - two0[1]).max()),
           "conj_one": float(np.abs(one[2] - np.conj(one[3])).max()),
           "conj_two": float(np.abs(two0[2] - np.conj(two0[3])).max()),
           # xis[4] = -xis[2]: evenness at complex xi (an earlier version compared xis[3] with
           # xis[4], which are related by xi -> -conj(xi), i.e. by conjugation, not by evenness)
           "even_complex_two": float(np.abs(two0[2] - two0[4]).max()),
           "even_complex_one": float(np.abs(one[2] - one[4]).max()),
           "scale_two": float(np.abs(two0).max())}
    print("symmetries", sym)
    rec["symmetries"] = sym
    # (c) Ward identities: e_j -> p_j on one leg, physical polarizations on the others
    ward = {}
    for leg in (0, 2):
        wp = [x.copy() for x in pols]
        wp[leg] = p[leg][None]
        wc = E.Config(p, wp)
        r = E.integrate_parallel(wc, [1.0, 0.7 + 0.5j], nodes, w, nu=args.nu, ntri=args.ntri)
        cls = {c: float(np.abs(r["classes"][c]).max()) for c in E.CLASSES}
        ward[leg] = {"one_max": float(np.abs(r["one"]).max()),
                     "two_max": float(np.abs(sum(r["classes"].values())).max()),
                     "class_max": cls}
        print("Ward leg", leg, ward[leg])
    rec["ward"] = ward
    save(f"pointchecks_nr{args.nr}_na{args.na}_nu{args.nu}_ntri{args.ntri}", rec)


def cmd_symmetry(args):
    """xi -> -xi and xi -> conj(xi) at complex xi, also near the |s| = 3.6 circle, at y = (0.21, 0.33, 0.46)."""
    y = (0.21, 0.33, 0.46)
    p, pols = dalitz_config(y)
    cfg = E.Config(p, pols)
    nodes, w = grid(args)
    out = {}
    for z in (0.7 + 0.5j, np.sqrt(3.6 * np.exp(1j * np.radians(30.0)))):
        r = E.integrate_parallel(cfg, [z, -z, np.conj(z)], nodes, w, nu=args.nu, ntri=args.ntri)
        one, two = r["one"], sum(r["classes"].values())
        out[str(z)] = {"even_one": float(np.abs(one[0] - one[1]).max() / np.abs(one[0]).max()),
                       "even_two": float(np.abs(two[0] - two[1]).max() / np.abs(two[0]).max()),
                       "conj_one": float(np.abs(one[0] - np.conj(one[2])).max() / np.abs(one[0]).max()),
                       "conj_two": float(np.abs(two[0] - np.conj(two[2])).max() / np.abs(two[0]).max())}
        print(z, out[str(z)], flush=True)
    save(f"symmetry_nr{args.nr}_na{args.na}", {"y": y, "grid": [args.nr, args.na, len(w)], "relative": out})


def cmd_ward(args):
    """Ward identity (e_j -> p_j on legs 0 and 2) of J^(1) and of the two-loop classes at |s| = rs,
    angles args.thetas, Dalitz point args.y: the class sum must vanish while each class does not."""
    y = tuple(float(v) for v in args.y.split(","))
    thetas = [float(t) for t in args.thetas.split(",")]
    xis = [np.sqrt(args.rs * np.exp(1j * np.radians(t))) for t in thetas]
    p, pols = dalitz_config(y)
    nodes, w = grid(args)
    ward = {}
    for leg in (0, 2):
        wp = [x.copy() for x in pols]
        wp[leg] = p[leg][None]
        r = E.integrate_parallel(E.Config(p, wp), xis, nodes, w, nu=args.nu, ntri=args.ntri)
        phys = E.integrate_parallel(E.Config(p, pols), xis[:1], nodes, w, nu=args.nu, ntri=args.ntri)
        two = sum(r["classes"].values())
        cls = max(float(np.abs(r["classes"][c]).max()) for c in E.CLASSES)
        ward[leg] = {"one_max": float(np.abs(r["one"]).max()), "two_max": float(np.abs(two).max()),
                     "class_max": cls, "two_over_class": float(np.abs(two).max()) / cls,
                     "physical_two_max_theta0": float(np.abs(sum(phys["classes"].values())).max()),
                     "minRe": r["minRe"]}
        print("Ward leg", leg, ward[leg], flush=True)
    save(f"ward_rs{args.rs}_y{args.y}_{args.tag}", {"y": y, "rs": args.rs, "thetas": thetas,
                                                    "grid": len(w), "ward": ward})


def fund_rule(n):
    """Collapsed Gauss rule on the sixth y1 >= y2 >= y3 of the Dalitz triangle, scaled so that
    sum_i w_i f(y_i) = int_T f dy1 dy2 for S3-symmetric f (weights sum to 1/2).
    Exact for polynomials of degree 2n - 2."""
    t, wt = E.gauss01(n)
    a, b = np.meshgrid(t, t, indexing="ij")
    wa, wb = np.meshgrid(wt, wt, indexing="ij")
    u, v = a.ravel(), ((1 - a) * b).ravel()
    w = (wa * wb * (1 - a)).ravel()
    V0, V1, V2 = np.array([1.0, 0, 0]), np.array([0.5, 0.5, 0]), np.array([1 / 3, 1 / 3, 1 / 3])
    y = V0 + u[:, None] * (V1 - V0) + v[:, None] * (V2 - V0)
    return y, w


def sym_basis(y, degree):
    """Symmetric monomials e2^i e3^j with 2i + 3j <= degree at Dalitz points y (M, 3)."""
    e2 = y[:, 0] * y[:, 1] + y[:, 1] * y[:, 2] + y[:, 0] * y[:, 2]
    e3 = y[:, 0] * y[:, 1] * y[:, 2]
    ij = [(i, j) for i in range(degree // 2 + 1) for j in range((degree - 2 * i) // 3 + 1)]
    return np.stack([e2 ** i * e3 ** j for i, j in ij], -1), ij


def sym_basis_integrals(ij):
    """Exact int_T e2^i e3^j dy1 dy2 over the Dalitz triangle (sympy)."""
    import sympy as sp
    a, b = sp.symbols("a b")
    c = 1 - a - b
    e2, e3 = a * b + b * c + a * c, a * b * c
    return [sp.integrate(sp.integrate(sp.expand(e2 ** i * e3 ** j), (b, 0, 1 - a)), (a, 0, 1)) for i, j in ij]


def _box_only_task(a):
    p, pols, xi, n = a
    return box_tensor(p, pols, xi, n)


def _density_full_task(a):
    import three_photon_amplitude as tpa
    s, feyn_n, dal_n = a
    return tpa.density_full(s, feyn_n, dal_n)


def cmd_density(args):
    """Gate 1 on the real axis: one-loop density and c0, c1 from the momentum-space J^(1)."""
    import multiprocessing as mp_
    y, wy = fund_rule(args.dal_n)
    nodes, w = grid(args)
    svals = [1.0, 2.5, 3.6]
    rho = np.zeros(len(svals))
    rho_box = np.zeros(len(svals))
    c_acc = np.zeros(2)
    worst_box = np.zeros(len(svals))
    t0 = time.time()
    Js, tasks = [], []
    for yi, wi in zip(y, wy):
        p, pols = dalitz_config(yi)
        cfg = E.Config(p, pols)
        xis = list(np.sqrt(svals)) + list(xi_circle(args.R, args.nx))
        r = E.integrate_parallel(cfg, xis, nodes, w, nu=args.nu, ntri=args.ntri, loops=1)
        J = r["one"]
        Js.append(J)
        tasks += [(p, pols, np.sqrt(s), args.feyn_n) for s in svals]
        for k, s in enumerate(svals):
            rho[k] += wi * (np.abs(J[k]) ** 2).sum() / 4608
        co = fft_coeffs(J[len(svals):], args.R)
        c_acc[0] += wi * (co[4] * co[4]).real.sum() / 4608
        c_acc[1] += wi * (2 * co[4] * co[6]).real.sum() / 4608
    print("momentum-space part done", round(time.time() - t0), "s", flush=True)
    with mp_.get_context("spawn").Pool(12) as pool:
        boxes = pool.map(_box_only_task, tasks, chunksize=1)
        dfull = pool.map(_density_full_task, [(s, args.feyn_n, args.dal_full) for s in svals])
    for i, wi in enumerate(wy):
        for k, s in enumerate(svals):
            b = boxes[i * len(svals) + k]
            worst_box[k] = max(worst_box[k], float(np.abs(Js[i][k] - b).max() / np.abs(b).max()))
            rho_box[k] += wi * (np.abs(b) ** 2).sum() / 4608
    dt = time.time() - t0
    rec = {"grid": [args.nr, args.na, args.scale, len(w)], "dal_n": args.dal_n, "seconds": dt,
           "feyn_n": args.feyn_n, "density_full_dal_n": args.dal_full,
           "max_rel_diff_to_box_on_nodes": dict(zip(map(str, svals), worst_box.tolist()))}
    for k, s in enumerate(svals):
        ref = dfull[k]
        rec[f"rho_s{s}"] = {"momentum_space": rho[k], "box_same_rule": rho_box[k], "density_full": ref,
                            "rel_diff": abs(rho[k] - ref) / ref}
        print(f"s={s}: rho {rho[k]:.10e}  box(same Dalitz rule) {rho_box[k]:.10e}  density_full {ref:.10e}"
              f"  rel {abs(rho[k] - ref) / ref:.2e}")
    for name, val, ex in (("c0", c_acc[0], C0), ("c1", c_acc[1], C1)):
        rec[name] = {"value": val, "exact": str(ex), "rel_err": abs(val - float(ex)) / float(ex)}
        print(f"{name}: {val:.12e} exact {float(ex):.12e} rel {abs(val - float(ex)) / float(ex):.2e}")
    print("worst relative difference to box on nodes", worst_box, "time", round(dt, 1))
    save(f"density_nr{args.nr}_na{args.na}_dal{args.dal_n}", rec)


def cmd_coefficients(args):
    """Gate 4: Taylor coefficients of F5 (s^4..s^7) from J^(1), J^(2) Taylor coefficients at the
    nodes of the fundamental-domain rule (exact to degree 2 dal_n - 2), and a symmetric fit."""
    y, wy = fund_rule(args.dal_n)
    nodes, w = grid(args)
    fN = np.zeros((len(y), 4))
    fN_cls = np.zeros((len(y), 4, 3))
    t0 = time.time()
    for i, yi in enumerate(y):
        p, pols = dalitz_config(yi)
        cfg = E.Config(p, pols)
        v = circle_values(cfg, args.R, args.nx, nodes, w, args)
        one = fft_coeffs(v["one"], args.R)
        cls = {c: fft_coeffs(v[c], args.R) for c in E.CLASSES}
        n = np.arange(args.nx).reshape((args.nx,) + (1,) * 4)
        two = sum(cls.values()) + (5 * n / 8) * one
        for N in range(4, 8):
            fN[i, N - 4] = sum((2 * one[a] * two[2 * N - a]).real.sum()
                               for a in range(4, 2 * N - 3, 2))
            parts = [cls[c] for c in E.CLASSES]
            for ci, part in enumerate(parts):
                fN_cls[i, N - 4, ci] = sum((2 * one[a] * part[2 * N - a]).real.sum()
                                           for a in range(4, 2 * N - 3, 2))
        print(f"node {i} y={np.round(yi, 4)} f4..f7 {fN[i]} ({time.time() - t0:.0f}s, minRe {v['minRe']:.3f})",
              flush=True)
    dt = time.time() - t0
    rule = (wy[:, None] * fN).sum(0) / 4608
    rec = {"grid": [args.nr, args.na, args.scale, len(w)], "dal_n": args.dal_n, "R": args.R, "nx": args.nx,
           "nu": args.nu, "ntri": args.ntri, "seconds": dt, "nodes_y": y.tolist(), "fN": fN.tolist()}
    for N in range(4, 8):
        X, ij = sym_basis(y, N)
        coef, res, *_ = np.linalg.lstsq(X, fN[:, N - 4], rcond=None)
        fit = float(np.dot(coef, np.array([float(v) for v in sym_basis_integrals(ij)]))) / 4608
        resid = float(np.abs(X @ coef - fN[:, N - 4]).max() / np.abs(fN[:, N - 4]).max())
        ex = float(EXACT_F5[N])
        rec[f"s{N}"] = {"rule": rule[N - 4], "fit": fit, "fit_max_rel_residual": resid, "exact": str(EXACT_F5[N]),
                        "rel_err_rule": abs(rule[N - 4] - ex) / ex, "rel_err_fit": abs(fit - ex) / ex,
                        "rule_exact_for_degree": 2 * args.dal_n - 2}
        print(f"s^{N}: rule {rule[N - 4]:.10e} fit {fit:.10e} exact {ex:.10e} "
              f"rel(rule) {abs(rule[N - 4] - ex) / ex:.2e} rel(fit) {abs(fit - ex) / ex:.2e} fit-resid {resid:.1e}")
    save(f"coefficients_nr{args.nr}_na{args.na}_dal{args.dal_n}_R{args.R}", rec)


def node_fN(cfg, R, nx, nodes, w, args):
    """Polarization-summed F5 Taylor integrands f4..f7 (times 4608) at one Dalitz point, from
    Cauchy-FFT of J^(1) and J^(2)_OS on |xi| = R with nx points."""
    v = circle_values(cfg, R, nx, nodes, w, args)
    one = fft_coeffs(v["one"], R)
    n = np.arange(nx).reshape((nx,) + (1,) * 4)
    two = sum(fft_coeffs(v[c], R) for c in E.CLASSES) + (5 * n / 8) * one
    return np.array([sum((2 * one[a] * two[2 * N - a]).real.sum() for a in range(4, 2 * N - 3, 2))
                     for N in range(4, 8)])


def cmd_alias(args):
    """Source of the common ~2e-7 offset of the gate-4 coefficients: recompute f4..f7 at a few nodes of
    fund_rule(dal_n) with nx = 32 (aliasing (R/2)^32) and with R = 0.6, nx = 16, on the same outer grid,
    and compare with the nx = 16, R = 0.8 values stored by `coefficients`."""
    with open(OUT) as f:
        stored = json.load(f)[f"coefficients_nr{args.nr}_na{args.na}_dal{args.dal_n}_R0.8"]
    y, wy = fund_rule(args.dal_n)
    nodes, w = grid(args)
    out = {}
    for i in [int(k) for k in args.node_list.split(",")]:
        p, pols = dalitz_config(y[i])
        cfg = E.Config(p, pols)
        old = np.array(stored["fN"][i])
        r = {}
        for R, nx in ((0.8, 32), (0.6, 16)):
            t0 = time.time()
            new = node_fN(cfg, R, nx, nodes, w, args)
            r[f"R{R}_nx{nx}"] = {"fN": new.tolist(), "rel_change_vs_R0.8_nx16": ((old - new) / new).tolist(),
                                 "seconds": time.time() - t0}
            print(f"node {i} R={R} nx={nx}: (old-new)/new = {np.round((old - new) / new, 10)}", flush=True)
        out[str(i)] = {"y": y[i].tolist(), "fN_R0.8_nx16": old.tolist(), **r}
    save(f"alias_nr{args.nr}_na{args.na}_dal{args.dal_n}", {"nodes": out, "aliasing_estimate_(R/2)^16": 0.4 ** 16})


def box_with_derivative(p, pols, xi, feyn_n, h=1e-3):
    """(J^(1)(xi), xi dJ^(1)/dxi) from box(full=True), central difference in log xi."""
    j0 = box_tensor(p, pols, xi, feyn_n)
    jp = box_tensor(p, pols, xi * (1 + h), feyn_n)
    jm = box_tensor(p, pols, xi * (1 - h), feyn_n)
    return j0, (jp - jm) / (2 * h)


def _box_task(a):
    p, pols, xi, n = a
    return box_with_derivative(p, pols, xi, n)


def cmd_circle(args):
    """Gate 5: F5^1PI(s) on |s| = rs at the angles args.thetas (degrees)."""
    thetas = [float(t) for t in args.thetas.split(",")]
    svals = [args.rs * np.exp(1j * np.radians(t)) for t in thetas]
    xis = [np.sqrt(s) for s in svals]
    y, wy = fund_rule(args.dal_n)
    nodes, w = grid(args)
    F = np.zeros(len(xis), complex)
    F_one_mine = np.zeros(len(xis), complex)
    F_cls = {c: np.zeros(len(xis), complex) for c in E.CLASSES + ("os",)}
    worst = np.zeros(len(xis))
    t0 = time.time()
    gname = args.grid_name or f"nr{args.nr}_na{args.na}_s{args.scale}_sp{args.split_n}"
    key = f"circle_rs{args.rs}_{gname}_dal{args.dal_n}_nu{args.nu}_ntri{args.ntri}_{args.tag}"
    per_node = []
    gauge = {}
    i0, t_prev = 0, 0.0
    if os.path.exists(OUT):                                   # resume an interrupted run of the same key
        with open(OUT) as f:
            old = json.load(f).get(key)
        if old and old["thetas_deg"] == thetas and old["nodes_done"] < old["nodes_total"]:
            i0, t_prev, per_node = old["nodes_done"], old["seconds"], old["per_node"]
            F = np.array([complex(*v) for v in old["F5"]])
            F_one_mine = np.array([complex(*v) for v in old["node0_integrand_with_box_J1"]])
            F_cls = {c: np.array([complex(*v) for v in old["F5_parts"][c]]) for c in F_cls}
            gauge = old["one_loop_gauge_node0_vs_box"]
            print(f"resuming {key} at node {i0}", flush=True)
    t0 = time.time() - t_prev
    for i, (yi, wi) in enumerate(zip(y, wy)):
        if i < i0:
            continue
        p, pols = dalitz_config(yi)
        cfg = E.Config(p, pols)
        r = E.integrate_parallel(cfg, xis, nodes, w, nu=args.nu, ntri=args.ntri)
        node = []
        for k, xi in enumerate(xis):
            j1 = r["one"][k]                                   # momentum-space J^(1), same grid
            os_shift = (5 / 8) * r["xi_d_one"][k]
            two = sum(r["classes"][c][k] for c in E.CLASSES) + os_shift
            if i == 0 and args.feyn_n > 0:                     # one-loop gauge of the outer grid
                jb, djb = box_with_derivative(p, pols, xi, args.feyn_n)
                worst[k] = float(np.abs(j1 - jb).max() / np.abs(jb).max())
                gauge[str(thetas[k])] = {"J1_rel": worst[k],
                                         "xidJ1_rel": float(np.abs(r["xi_d_one"][k] - djb).max() / np.abs(djb).max())}
                F_one_mine[k] = 2 * (jb * two).sum() / 4608     # node-0 integrand with box J^(1)
            val = 2 * (j1 * two).sum() / 4608
            F[k] += wi * val
            for c in E.CLASSES:
                F_cls[c][k] += wi * 2 * (j1 * r["classes"][c][k]).sum() / 4608
            F_cls["os"][k] += wi * 2 * (j1 * os_shift).sum() / 4608
            node.append(cplx(val))
        per_node.append({"y": yi.tolist(), "w": wi, "integrand": node, "minRe": r["minRe"]})
        print(f"node {i}/{len(y)} ({time.time() - t0:.0f}s) minRe {r['minRe']:.3f} "
              f"partial F5 {[f'{abs(f):.4g}' for f in F]}", flush=True)
        rec = {"rs": args.rs, "thetas_deg": thetas, "grid": [args.nr, args.na, args.scale, len(w), args.split_r,
               args.split_n], "grid_name": args.grid_name, "dal_n": args.dal_n, "nu": args.nu, "ntri": args.ntri, "feyn_n": args.feyn_n,
               "nodes_done": i + 1, "nodes_total": len(y), "seconds": time.time() - t0,
               "F5": [cplx(f) for f in F], "absF5": [abs(f) for f in F],
               "node0_integrand_with_box_J1": [cplx(f) for f in F_one_mine],
               "F5_parts": {c: [cplx(f) for f in v] for c, v in F_cls.items()},
               "one_loop_gauge_node0_vs_box": gauge, "per_node": per_node}
        save(key, rec)
    for t, f, wv in zip(thetas, F, worst):
        print(f"theta {t:7.2f}  F5 {f.real:+.6e} {f.imag:+.6e}i  |F5| {abs(f):.6e}  one-loop gauge (node 0) {wv:.1e}")


GAUGE_GRIDS = {
    "base": dict(nr=24, na=10, scale=1.0, split=None),
    "split": dict(nr=24, na=12, scale=1.0, split=(0.6, 16)),
    "split_fine": dict(nr=32, na=16, scale=1.0, split=(0.6, 24)),
    "mixed": dict(mixed=(0.8, 20, 16, 24, 10)),
    "mixed_fine": dict(mixed=(0.8, 28, 22, 28, 12)),
    "mixed_xfine": dict(mixed=(0.8, 36, 28, 32, 14)),
}


def make_grid(name):
    g = GAUGE_GRIDS[name]
    if "mixed" in g:
        return E.outer_grid_mixed(*g["mixed"])
    return E.outer_grid(g["nr"], g["na"], g["na"], 2 * g["na"], scale=g["scale"], split=g["split"])


def cmd_gauge(args):
    """One-loop gauge of outer grids on |s| = rs: J^(1) and xi dJ^(1)/dxi against box(full=True)."""
    thetas = [float(t) for t in args.thetas.split(",")]
    xis = [np.sqrt(args.rs * np.exp(1j * np.radians(t))) for t in thetas]
    y = (0.5, 0.3, 0.2)
    p, pols = dalitz_config(y)
    cfg = E.Config(p, pols)
    import multiprocessing as mp_
    tasks = [(p, pols, xi, n) for xi in xis for n in (args.feyn_n - 4, args.feyn_n)]
    with mp_.get_context("spawn").Pool(min(12, len(tasks))) as pool:
        boxes = pool.map(_box_task, tasks, chunksize=1)
    ref = {}
    for k, t in enumerate(thetas):
        lo, hi = boxes[2 * k], boxes[2 * k + 1]
        ref[t] = (hi, max(float(np.abs(hi[0] - lo[0]).max() / np.abs(hi[0]).max()),
                          float(np.abs(hi[1] - lo[1]).max() / np.abs(hi[1]).max())))
        print(f"box theta {t}: rule change {ref[t][1]:.1e}", flush=True)
    rec = {"y": y, "rs": args.rs, "thetas": thetas, "feyn_n": args.feyn_n, "grids": {}}
    for name in args.grids.split(","):
        g = GAUGE_GRIDS[name]
        nodes, w = make_grid(name)
        t0 = time.time()
        r = E.integrate_parallel(cfg, xis, nodes, w, loops=1)
        out = {}
        for k, t in enumerate(thetas):
            (jb, djb), rc = ref[t]
            out[t] = {"J1_rel": float(np.abs(r["one"][k] - jb).max() / np.abs(jb).max()),
                      "xidJ1_rel": float(np.abs(r["xi_d_one"][k] - djb).max() / np.abs(djb).max()),
                      "box_rule_change": rc}
        rec["grids"][name] = {"spec": str(g), "nodes": len(w), "seconds": time.time() - t0, "res": out}
        print(name, len(w), "nodes", {t: (f"{v['J1_rel']:.1e}", f"{v['xidJ1_rel']:.1e}") for t, v in out.items()},
              flush=True)
    save(f"gauge_rs{args.rs}_{args.tag}", rec)


def cmd_refine(args):
    """Quadrature convergence of the F5 integrand at one Dalitz point y and a few angles:
    outer grid (named) and inner rules (nu, ntri) varied; settings 'grid:nu:ntri', the last
    one is the reference."""
    y = tuple(float(v) for v in args.y.split(","))
    thetas = [float(t) for t in args.thetas.split(",")]
    xis = [np.sqrt(args.rs * np.exp(1j * np.radians(t))) for t in thetas]
    p, pols = dalitz_config(y)
    cfg = E.Config(p, pols)
    out, tens = {}, {}
    for st in args.settings.split(","):
        gname, nu, ntri = st.split(":")
        nodes, w = make_grid(gname)
        t0 = time.time()
        r = E.integrate_parallel(cfg, xis, nodes, w, nu=int(nu), ntri=int(ntri))
        j1 = r["one"]
        two = sum(r["classes"][c] for c in E.CLASSES) + (5 / 8) * r["xi_d_one"]
        val = [2 * (j1[k] * two[k]).sum() / 4608 for k in range(len(xis))]
        tens[st] = (j1, two, val)
        out[st] = {"nodes": len(w), "seconds": time.time() - t0, "minRe": r["minRe"],
                   "integrand": {str(t): cplx(v) for t, v in zip(thetas, val)},
                   "abs_integrand": {str(t): abs(v) for t, v in zip(thetas, val)}}
        print(st, len(w), "nodes", round(time.time() - t0), "s", {t: f"{abs(v):.8e}" for t, v in zip(thetas, val)},
              flush=True)
    ref = args.settings.split(",")[-1]
    for st in out:
        j1r, twr, vr = tens[ref]
        j1, two, v = tens[st]
        out[st]["rel_diff_to_ref"] = {
            str(t): {"J1": float(np.abs(j1[k] - j1r[k]).max() / np.abs(j1r[k]).max()),
                     "J2": float(np.abs(two[k] - twr[k]).max() / np.abs(twr[k]).max()),
                     "integrand": float(abs(v[k] - vr[k]) / abs(vr[k]))}
            for k, t in enumerate(thetas)}
        print(st, out[st]["rel_diff_to_ref"], flush=True)
    save(f"refine_rs{args.rs}_y{args.y}_{args.tag}", {"y": y, "rs": args.rs, "thetas": thetas, "reference": ref,
                                                      "settings": out})


def cmd_summary(args):
    """M_R from saved circle records: --circle-main (all angles), --circle-dal (same grid, other Dalitz
    rule, a few angles), --circle-fine (finer grid, a few angles), --refine-key (integrand convergence).
    The error budget adds the moduli of the observed changes (grid, inner rules, Dalitz rule)."""
    with open(OUT) as f:
        data = json.load(f)

    def absF(key):
        r = data[key]
        return {float(t): a for t, a in zip(r["thetas_deg"], r["absF5"])}, r

    main_, rmain = absF(args.circle_main)
    tmax = max(main_, key=main_.get)
    rec = {"main": args.circle_main, "absF5_main": main_, "theta_max_deg": tmax, "M_main": main_[tmax],
           "nodes_done_main": [rmain["nodes_done"], rmain["nodes_total"]]}
    prof = {}
    for pk in filter(None, args.profile.split(",")):     # angle profile (coarser runs, all angles)
        a, _ = absF(pk)
        prof[pk] = a
    if prof:
        allp = {t: v for a in prof.values() for t, v in a.items()}
        rec["profile"] = prof
        rec["profile_argmax_deg"] = max(allp, key=allp.get)
        rec["profile_monotone_decreasing"] = all(
            a[t1] >= a[t2] for a in prof.values() for t1, t2 in zip(sorted(a), sorted(a)[1:]))
    best, budget = main_[tmax], {}
    if args.circle_dal:
        d, rd = absF(args.circle_dal)
        budget["dalitz_rule"] = abs(d[tmax] - main_[tmax]) / d[tmax]
        rec["absF5_dal"] = d
        best = d[tmax]
    if args.circle_fine:
        g, rg = absF(args.circle_fine)
        budget["outer_grid_circle"] = abs(g[tmax] - main_[tmax]) / g[tmax]
        rec["absF5_fine"] = g
    main_setting = (data[args.circle_main].get("grid_name") or "base") + f":{rmain['nu']}:{rmain['ntri']}"
    rec["main_setting"] = main_setting
    for rk in filter(None, args.refine_key.split(",")):
        rr = data[rk]
        s = rr["settings"]
        t = str(float(tmax))
        ref = complex(*s[rr["reference"]]["integrand"][t])
        rec.setdefault("refine", {})[rk] = {k: v["rel_diff_to_ref"][t]["integrand"] for k, v in s.items()}
        if main_setting in s:   # outer grid (and inner rules, if the reference differs) of the main run
            d = abs(complex(*s[main_setting]["integrand"][t]) - ref) / abs(ref)
            budget["outer_grid"] = max(budget.get("outer_grid", 0.0), d)
        for k in s:              # inner rules doubled on a common outer grid
            if k.endswith(":32:16") and k.replace(":32:16", ":16:10") in s:
                a = complex(*s[k]["integrand"][t])
                b = complex(*s[k.replace(":32:16", ":16:10")]["integrand"][t])
                budget["inner_rules"] = max(budget.get("inner_rules", 0.0), abs(a - b) / abs(a))
    rec["budget_rel"] = budget
    tot = sum(budget.values())
    rec["M_R"] = best
    rec["M_R_rel_err"] = tot
    rec["M_R_interval"] = [best * (1 - tot), best * (1 + tot)]
    rec["bound_5p64_ratio"] = best * (1 + tot) / 5.64
    print(json.dumps(rec, indent=1, default=str))
    save("summary_O4_" + args.tag, rec)


def cmd_budget(args):
    """M_R = max |F5| on |s| = 3.6 and its error budget from saved records (no new integration):
    base grid dal 3 (all angles), base dal 4 (theta = 0, 5), mixed grid dal 3 (theta = 0), and the
    refine_* integrand convergence at two Dalitz points. Saved under summary_O4_MR."""
    with open(OUT) as f:
        d = json.load(f)
    A = d["circle_rs3.6_base_dal3_nu16_ntri10_A"]
    A4 = d["circle_rs3.6_base_dal4_nu16_ntri10_A4"]
    M3 = d["circle_rs3.6_mixed_dal3_nu16_ntri10_M3"]
    assert M3["nodes_done"] == M3["nodes_total"] and A["nodes_done"] == A["nodes_total"]
    F = lambda r, t: complex(*r["F5"][r["thetas_deg"].index(t)])
    a3, a4, m3 = F(A, 0.0), F(A4, 0.0), F(M3, 0.0)
    grid_corr = (m3 - a3) / a3                    # base -> mixed, same Dalitz rule
    dal_corr = (a4 - a3) / a3                     # dal 3 -> dal 4, same grid
    best = m3 * (1 + dal_corr)                    # mixed grid, dal-4 equivalent
    rc = d["refine_rs3.6_y0.5,0.3,0.2_v1"]["settings"]
    rk = d["refine_rs3.6_y0.877,0.0897,0.0333_corner"]["settings"]
    iv = lambda s, k, t="0.0": complex(*s[k]["integrand"][t])
    mixed_vs_fine = abs(iv(rc, "mixed:16:10") - iv(rc, "mixed_fine:16:10")) / abs(iv(rc, "mixed_fine:16:10"))
    inner = max(abs(iv(rc, "mixed:32:16") - iv(rc, "mixed:16:10")) / abs(iv(rc, "mixed:32:16")),
                abs(iv(rk, "mixed:32:16") - iv(rk, "mixed:16:10")) / abs(iv(rk, "mixed:32:16")))
    base_vs_ref = {"centre": abs(iv(rc, "base:16:10") - iv(rc, "mixed_fine:16:10")) / abs(iv(rc, "mixed_fine:16:10")),
                   "corner": abs(iv(rk, "base:16:10") - iv(rk, "mixed:32:16")) / abs(iv(rk, "mixed:32:16"))}
    budget = {"outer_grid (mixed vs mixed_fine, x3 safety)": 3 * mixed_vs_fine,
              "inner_rules (nu,ntri doubled)": inner,
              "dalitz_rule (|dal4 - dal3|, taken as the dal-4 uncertainty)": abs(dal_corr),
              "fft/aliasing": 0.0}
    tot = sum(budget.values())
    prof = {t: a for t, a in zip(A["thetas_deg"], A["absF5"])}
    rec = {"F5_base_dal3_theta0": cplx(a3), "F5_base_dal4_theta0": cplx(a4), "F5_mixed_dal3_theta0": cplx(m3),
           "grid_correction_base_to_mixed_rel": grid_corr.real, "dalitz_correction_dal3_to_dal4_rel": dal_corr.real,
           "dalitz_change_theta5_rel": abs(F(A4, 5.0) - F(A, 5.0)) / abs(F(A, 5.0)),
           "refine_base_vs_reference_rel": base_vs_ref, "refine_mixed_vs_mixed_fine_rel": mixed_vs_fine,
           "M_R": abs(best), "Im_over_Re_theta0": abs(best.imag / best.real), "budget_rel": budget,
           "M_R_rel_err": tot, "M_R_interval": [abs(best) * (1 - tot), abs(best) * (1 + tot)],
           "ratio_to_5.64": abs(best) * (1 + tot) / 5.64,
           "profile_base_dal3_absF5": prof, "profile_argmax_deg": max(prof, key=prof.get),
           "profile_strictly_decreasing": all(prof[t1] > prof[t2] for t1, t2 in zip(sorted(prof), sorted(prof)[1:])),
           "taylor_through_s7_at_3.6": sum(float(EXACT_F5[N]) * 3.6 ** N for N in range(4, 8)),
           "tag": "NUMERICAL EVIDENCE"}
    print(json.dumps(rec, indent=1, default=str))
    save("summary_O4_MR", rec)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd")
    ap.add_argument("--nr", type=int, default=24)
    ap.add_argument("--na", type=int, default=10)
    ap.add_argument("--scale", type=float, default=1.0)
    ap.add_argument("--split-r", type=float, default=0.0)
    ap.add_argument("--split-n", type=int, default=0)
    ap.add_argument("--nu", type=int, default=16)
    ap.add_argument("--ntri", type=int, default=10)
    ap.add_argument("--R", type=float, default=0.8)
    ap.add_argument("--nx", type=int, default=16)
    ap.add_argument("--no-symmetry", action="store_true")
    ap.add_argument("--dal-n", type=int, default=4)
    ap.add_argument("--feyn-n", type=int, default=24)
    ap.add_argument("--rs", type=float, default=3.6)
    ap.add_argument("--thetas", default="0,22.5,45,67.5,90,112.5,135,157.5,180")
    ap.add_argument("--tag", default="")
    ap.add_argument("--grids", default="base,split,split_fine")
    ap.add_argument("--dal-full", type=int, default=6)
    ap.add_argument("--grid-name", default="", help="named outer grid from GAUGE_GRIDS (overrides --nr etc.)")
    ap.add_argument("--y", default="0.5,0.3,0.2")
    ap.add_argument("--settings", default="base:16:10,split:16:10,mixed:16:10,mixed:32:16,mixed_fine:16:10")
    ap.add_argument("--node-list", default="2,13")
    ap.add_argument("--profile", default="")
    ap.add_argument("--circle-main", default="")
    ap.add_argument("--circle-dal", default="")
    ap.add_argument("--circle-fine", default="")
    ap.add_argument("--refine-key", default="")
    args = ap.parse_args()
    {"summary": cmd_summary, "budget": cmd_budget, "bconfig": cmd_bconfig, "pointchecks": cmd_pointchecks, "density": cmd_density,
     "coefficients": cmd_coefficients, "circle": cmd_circle, "gauge": cmd_gauge,
     "refine": cmd_refine, "symmetry": cmd_symmetry, "ward": cmd_ward, "alias": cmd_alias}[args.cmd](args)


if __name__ == "__main__":
    main()
