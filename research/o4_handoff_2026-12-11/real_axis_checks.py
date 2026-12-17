"""Direct real-axis values at the circle endpoint and at the physical pilot.

The real Wick-time halves are conjugate and the out-of-plane reflection
removes the amplitudes odd in normal polarizations. Output is float64.
The alias check also reuses the exact historical Dalitz node and outer grid.
"""
import argparse
import hashlib
import json
import multiprocessing as mp
from pathlib import Path
from types import SimpleNamespace

from measure_c8 import ROOT, engine, gates, measure, np


def physical_point(y, xi, nodes, weights, pool, workers):
    p, pols = gates.dalitz_config(y)
    cfg = engine.Config(p, pols)
    r = engine.integrate_parallel(cfg, [xi], nodes, weights, nu=16, ntri=10,
                                  pool=pool, nproc=workers)
    one = r["one"][0].real
    two = (sum(r["classes"].values())[0] + (5/8)*r["xi_d_one"][0]).real
    parity = np.zeros(cfg.npol, int)
    for i, basis in enumerate(pols):
        shape = [1]*4
        shape[i] = len(basis)
        normal = np.abs(basis[:, 3])
        assert np.all((normal == 0) | (normal == 1))
        parity += normal.astype(int).reshape(shape)
    return float((2 * one * two)[parity % 2 == 0].sum()/4608), float(r["minRe"])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("job", choices=["endpoint", "pilot", "alias"])
    ap.add_argument("--grid", choices=["base", "mixed", "mixed_fine"], default="mixed")
    ap.add_argument("--dal", type=int, default=4)
    ap.add_argument("--workers", type=int, default=6)
    args = ap.parse_args()
    pool_ctx = mp.get_context("spawn")
    if args.job == "alias":
        nodes, weights = gates.make_grid("base")
        ys, _ = gates.fund_rule(4)
        with pool_ctx.Pool(args.workers) as pool:
            cfg = SimpleNamespace(nx=32, radius=.8, nu=16, ntri=10, workers=args.workers)
            row = measure(ys[2], nodes, weights, cfg, pool, True)
        old = json.loads(Path(gates.OUT).read_bytes())["coefficients_nr24_na10_dal4_R0.8"]
        old_node = np.array(old["fN"][2])/4608
        row["old_over_new_minus_one"] = (old_node / row["values"][:4] - 1).tolist()
        row["old_vs_decimated"] = (old_node / row["half_order"][:4] - 1).tolist()
        (ROOT / "output/data/o4_alias_node2.json").write_text(json.dumps(row, indent=2))
        print(row, flush=True)
        return
    if args.job == "pilot":
        from flint import arb, ctx
        ctx.prec = 192
        x = (1 + arb.legendre_p_root(100, 70)) * 7 / 8
        xi = float(x.mid())
    else:
        xi = np.sqrt(3.6)
    nodes, weights = gates.make_grid(args.grid)
    assert np.all(nodes[:, 2] != 0) and np.all(nodes[:, 3] != 0)
    select = (nodes[:, 2] > 0) & (nodes[:, 3] > 0)
    nodes, weights = nodes[select], 4*weights[select]
    ys, wy = gates.fund_rule(args.dal)
    dest = ROOT / "output/data" / f"o4_{args.job}_{args.grid}_dal{args.dal}.json"
    config = {"x": xi, "grid": args.grid, "dal": args.dal, "nu": 16, "ntri": 10,
              "source": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              "engine": hashlib.sha256(Path(engine.__file__).read_bytes()).hexdigest()}
    rec = json.loads(dest.read_bytes()) if dest.exists() else {"settings": config, "rows": []}
    if rec["settings"] != config:
        raise ValueError("Incompatible checkpoint: " + str(dest))
    def save():
        tmp = dest.with_suffix(".tmp")
        tmp.write_text(json.dumps(rec, indent=2, allow_nan=False))
        tmp.replace(dest)
    with pool_ctx.Pool(args.workers) as pool:
        for y, w in list(zip(ys, wy))[len(rec["rows"]):]:
            val, mr = physical_point(y, xi, nodes, weights, pool, args.workers)
            rec["rows"].append(dict(y=y.tolist(), w=float(w), integrand=val, minRe=mr))
            save()
            print(dest.name, len(rec["rows"]), "/", len(wy), flush=True)
    rec["F5"] = sum(row["w"]*row["integrand"] for row in rec["rows"])
    rec["P7"] = sum(float(c)*xi**(2*p) for p, c in gates.EXACT_F5.items())
    rec["F5_minus_P7"] = rec["F5"] - rec["P7"]
    save()


if __name__ == "__main__":
    main()
