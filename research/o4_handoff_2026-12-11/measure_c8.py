"""Numerical C4..C8 from the two-loop engine and the exact degree-eight rule.

Run in the pinned environment. Each configuration has a distinct atomic
checkpoint in output/data. --control repeats a nonsymmetric triple after a
cyclic permutation on the full sphere, using a different Fourier order.
"""
import argparse
import hashlib
import json
import multiprocessing as mp
import os
from pathlib import Path
import sys

for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[var] = "1"

import numpy as np
from c8_dalitz import rational_rule

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "reproducibility"))
import o4_gates as gates
import o4_two_loop_numeric as engine


def measure(y, nodes, weights, args, pool, folded):
    p, pols = gates.dalitz_config(y)
    cfg = engine.Config(p, pols)
    # Reflection across the xy decay plane pairs +lz and -lz. An odd
    # number of normal polarizations gives zero on the full sphere.
    if folded:
        assert np.all(p[:, 3] == 0) and np.all(nodes[:, 2] != 0)
        pos = nodes[:, 2] > 0
        weights, nodes = 2 * weights[pos], nodes[pos]
    normal_count = np.zeros(cfg.npol, int)
    for leg, basis in enumerate(pols):
        normal = np.abs(basis[:, 3])
        assert np.all((normal == 0) | (normal == 1))
        shape = [1] * 4
        shape[leg] = len(basis)
        normal_count += normal.astype(int).reshape(shape)
    # Evenness in xi gives a Fourier circle in s. Schwarz reflection
    # provides its lower half after the reflection-symmetric integration.
    ns = args.nx // 2
    xi = args.radius * np.exp(1j * np.pi * np.arange(ns // 2 + 1) / ns)
    out = engine.integrate_parallel(cfg, xi, nodes, weights, args.nu, args.ntri,
                                    nproc=args.workers, pool=pool)
    def fourier(upper, stride):
        top = upper[::stride]
        full = np.concatenate([top, top[-2:0:-1].conj()])
        coeff = gates.fft_coeffs(full, args.radius**2)
        if folded:
            coeff[:, normal_count % 2 == 1] = 0
        return coeff

    def interference(stride):
        one = fourier(out["one"], stride)
        two = fourier(sum(out["classes"].values()), stride)
        for j in range(2, 7):
            two[j] += (5 * (2*j) / 8) * one[j]
        return [float(sum(np.vdot(one[j], two[n-j]).real for j in range(2, n-1))
                      * 2 / 4608) for n in range(4, 9)]

    return {"y": list(y), "values": interference(1), "half_order": interference(2),
            "min_real_denominator": float(out["minRe"])}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key, value in (("nr", 18), ("na", 8), ("nu", 12), ("ntri", 8),
                       ("nx", 32), ("workers", 6)):
        parser.add_argument("--" + key, type=int, default=value)
    parser.add_argument("--radius", type=float, default=.8)
    parser.add_argument("--control", action="store_true")
    args = parser.parse_args()
    if args.nx % 8 or args.nx < 32 or args.na % 2 or not 0 < args.radius < 2:
        parser.error("use nx >=32 divisible by eight, even na, and 0 < radius < 2")
    spec = {k: v for k, v in vars(args).items() if k != "workers"}
    for path in (Path(__file__), Path(engine.__file__), Path(gates.__file__),
                 Path(__file__).with_name("c8_dalitz.py")):
        spec[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
    tag = f"{args.nr}_{args.na}_{args.nu}_{args.ntri}_fft{args.nx}_r{args.radius}"
    name = "o4_c8_" + tag + ("_control" if args.control else "") + ".json"
    dest = ROOT / "output/data" / name
    rec = json.loads(dest.read_bytes()) if dest.exists() else {"settings": spec, "rows": []}
    if spec != rec["settings"]:
        raise ValueError("Checkpoint source or settings differ: " + str(dest))
    rule = [(tuple(map(float, y)), float(w)) for y, w in rational_rule()]
    if args.control:
        y, w = rule[1]
        rule = [(y[1:] + y[:1], w)]
    nodes, weights = engine.outer_grid(args.nr, args.na, args.na, 2 * args.na)
    def save():
        tmp = dest.with_suffix(".tmp")
        tmp.write_text(json.dumps(rec, indent=2, allow_nan=False), encoding="utf-8")
        tmp.replace(dest)
    with mp.get_context("spawn").Pool(args.workers) as pool:
        for y, w in rule[len(rec["rows"]):]:
            row = measure(y, nodes, weights, args, pool, not args.control)
            rec["rows"].append(dict(row, area_weight=w))
            save()
            print(name, len(rec["rows"]), "/", len(rule), flush=True)
    if not args.control:
        rec["C4_to_C8"] = np.sum([np.array(r["values"]) * r["area_weight"]
                                    for r in rec["rows"]], axis=0).tolist()
        rec["C8_over_exact_C7"] = rec["C4_to_C8"][-1] / float(gates.EXACT_F5[7])
        save()
    print(dest, flush=True)


if __name__ == "__main__":
    main()
