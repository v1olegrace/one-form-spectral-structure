"""Sum over parity-even polarizations of |J1|, |J2| at the Dalitz nodes, coarse grid (NUMERICAL EVIDENCE)."""
import json, sys
import numpy as np
sys.path.insert(0, "research/o4_handoff_2026-12-11")
from real_axis_checks import engine, gates, mp

if __name__ == "__main__":
    nodes, weights = engine.outer_grid(14, 6, 6, 12)
    sel = (nodes[:, 2] > 0) & (nodes[:, 3] > 0)
    nodes, weights = nodes[sel], weights[sel] * 4
    ys, wy = gates.fund_rule(3)
    out = {}
    with mp.get_context("spawn").Pool(6) as pool:
        for key in ("0.721008272056845", "1.043799543948948", "1.3793584135048667", "1.6643687522054904"):
            A1 = A2 = F = 0.0
            for y, w in zip(ys, wy):
                p, pols = gates.dalitz_config(y)
                cfg = engine.Config(p, pols)
                r = engine.integrate_parallel(cfg, [float(key)], nodes, weights, pool=pool, nproc=6)
                one = r["one"][0].real
                two = (sum(r["classes"].values())[0] + 0.625 * r["xi_d_one"][0]).real
                par = np.zeros(cfg.npol, int)
                for i, b in enumerate(pols):
                    sh = [1] * 4; sh[i] = len(b)
                    par += np.abs(b[:, 3]).astype(int).reshape(sh)
                ev = par % 2 == 0
                A1 += w * np.abs(one[ev]).sum() * 2 / 4608
                A2 += w * np.abs(two[ev]).sum() * 2 / 4608
                F += w * (one * two)[ev].sum() * 2 / 4608
            out[key] = dict(F5=F, A1=A1, A2=A2, n_even=int(ev.sum()))
            print(key, out[key], flush=True)
    json.dump(out, open(sys.argv[1], "w"), indent=1)
