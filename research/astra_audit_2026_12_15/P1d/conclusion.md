# Review of the extended ellipse search

The independent grid.py scan agrees with the supplied delta_scan.json for all four nodes. It uses the December 14 ranges for this comparison, including the first lower limit of \(-5\), and then uses the new route limits for the panel study. No physical node was integrated.

For \(x\) the exact decimal abscissa, \(\lambda=x/2\) and \(\delta=j/500\), the denominator condition is
\[
 c=\min\{1-\lambda-2\lambda(1+\lambda)\delta,\ 1-\lambda^2(1+2\delta)^2\}>0.
\]
Both entries decrease strictly. A failed margin ends the feasible grid. Test it in rational arithmetic. With \(\rho=2\delta+\sqrt{1+4\delta^2}\), bracket by doubling, bisect in integer order, then require the Arb upper cost at the selected order to pass and its predecessor to fail. This avoids a possible upward bias of one in a floating logarithmic guess. It agrees with the original code here.

| Node | First failed step | Minimizing steps inclusive | Vertex | Triangle | Cost |
|---|---:|---:|---:|---:|---:|
| 1 | 326 | 299 through 318 | 14 | 25 | 639 |
| 2 | 151 | 141 through 146 | 26 | 46 | 2142 |
| 3 | 67 | 64 | 54 | 94 | 8890 |
| 4 | 28 | 26 | 131 | 228 | 52115 |

The first two optima are ties. Choosing the smallest minimizing step preserves the largest denominator margin among them. The result optimizes the discrete proxy \(n_v+n_t^2\) on this grid. Wall-clock time and a continuum optimum are unknown. The original range ended at step 99 for implementation reasons. Its endpoint did not establish optimality.
