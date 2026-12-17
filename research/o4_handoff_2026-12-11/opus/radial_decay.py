"""Large-r decay of the outer integrand on spheres |l| = r (NUMERICAL EVIDENCE, scratch only).
f(xi) = subtracted integrand (two-loop on-shell combination, and one-loop), max over pol components.
R4 = f(xi) - sum_{k<=3} f_k xi^k with f_k from a trapezoid rule on |zeta| = rho (N points)."""
import json, sys
import numpy as np
sys.path.insert(0, "reproducibility")
import o4_two_loop_numeric as E
import o4_gates as gates

def values(cfg, lM, xi):
    o, bc, _ = E._chunk_values(cfg, lM, xi, 16, 10, zero=False)
    two = 0.25 * sum(bc[c] for c in E.CLASSES) + 0.625 * bc["xi_d_one"]
    return o, two

def main(out):
    ys, _ = gates.fund_rule(3)
    p, pols = gates.dalitz_config(ys[4])
    cfg = E.Config(p, pols)
    xi, rho, N = 0.721008272056845, 1.0, 16
    om, wo = E.sphere3_rule(6, 6, 12)
    rows = []
    for r in (1.0, 3.0, 10.0, 30.0, 100.0, 300.0, 1000.0):
        lM = E.wick(r * om)
        o0, bc0, _ = E._chunk_values(cfg, lM, 0.0, 16, 10, zero=True)
        t0 = 0.25 * sum(bc0[c] for c in E.CLASSES)
        o, t = values(cfg, lM, xi)
        f1, f2 = o - o0, t - t0
        zs = rho * np.exp(2j * np.pi * np.arange(N) / N)
        vals = [values(cfg, lM, z) for z in zs]
        V1 = np.stack([v[0] - o0 for v in vals]); V2 = np.stack([v[1] - t0 for v in vals])
        c1 = np.fft.fft(V1, axis=0) / N; c2 = np.fft.fft(V2, axis=0) / N
        T1 = sum(c1[k] * (xi / rho) ** k for k in range(4)); T2 = sum(c2[k] * (xi / rho) ** k for k in range(4))
        R1, R2 = f1 - T1, f2 - T2
        wb = wo.reshape((-1,) + (1,) * (f1.ndim - 1))
        row = dict(r=r)
        for name, a in (("f1", f1), ("f2", f2), ("R4_1", R1), ("R4_2", R2)):
            row[name + "_max"] = float(np.abs(a).max())
            row[name + "_avg"] = float(np.abs((wb * a).sum(0)).max())
        rows.append(row)
        print(" ".join("%s=%.3e" % kv for kv in row.items()), flush=True)
    json.dump(rows, open(out, "w"), indent=1)

if __name__ == "__main__":
    main(sys.argv[1])
