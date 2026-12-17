# From a single trace to a complete finite sum

**Viole LaPlace · 15 December 2026 · Numerical validation**

**Decision for review.** Retain the real paired-tail constant. Use endpoint moments for floating diagnostics. Require outward enclosures and an explicit arithmetic charge for any result used to infer a sign. Reflection reduces the proposed point counts. Production remains off.

[Arithmetic implementation](finite_rule.py) · [Symmetry check](reflection.py) · [Gauge tests](integrated_ward.json) · [Original orders and charges](../P1inner/conclusion.md)

## 1. Scope and observable

**Assumptions.** Use spinor QED in Feynman gauge with the engine's zero-momentum subtractions and on-shell mass conversion. Set \(\hbar=c=m_e=1\), use metric \((+---)\) and write \(s=q^2/m_e^2=\xi^2\) for timelike incoming momentum \(q\). Here \(\xi\) is the scale named x in the route files. All numbers below are dimensionless. External momenta \(k_i\) are incoming and given at unit scale. The three real photons have negative energy and \(k_i^2=0\). Their plane is the spatial \(xy\) plane. The virtual photon at rest has three spatial polarizations. Each real photon has two transverse ones. We check the shell, total momentum, transversality and polarization metric when constructing each ball geometry.

**Normalization.** For Euclidean loop momentum of length \(r\), Wick rotate to \(P=(iP_4,\mathbf P)\) and put \(p_i=P+\xi K_i\) for centered subset shifts \(K_i\). Use \(S(p)=(\not p+1)/(p^2-1)\) and \(\{\gamma^\mu,\gamma^\nu\}=2g^{\mu\nu}\). The measure is \(d^4P_E/\pi^2=2r^3dr\,d\Omega\), with unit sphere weight. A log panel thus carries \(2r^4d\log r\). Let \(J_1\) be the subtracted sum of six box traces. With \(\alpha/\pi\) stripped, the engine uses
\[
 J_2=\tfrac14\left[J_{\rm se}+J_{\rm vertex}+J_{\rm triangle}\right]_{\xi-0}
       +\tfrac58\,\xi\partial_\xi J_1 .
\]
The bracket denotes evaluation at \(\xi\) minus the same expression at zero. In each ordering the three classes have 4, 4 and 2 placements. Differentiation gives \(-S\,\xi\not K_i S\) in each of four slots. The mass term lies outside the quarter. These tests take the renormalization convention as input.

**Observable.** Write \(y_i=s_{jk}/s\) for the three pair fractions in common mass units, with \(\sum_i y_i=1\). For one real scale define the finite interference sum
\[
 F_{\rm grid}=\frac{1}{2304}\sum_{d}w_d
      \sum_{\lambda}\Re\big(\overline{J_{1,d\lambda}}\,J_{2,d\lambda}\big).
\]
The factor is \(2/4608\) from the two cross terms. The collapsed Gauss coordinates \(a,b\in[0,1]\) give \(v=(1-a)b\) and \(y=(1-a/2-2v/3,a/2+v/3,v/3)\). The Jacobian on this sector is \((1-a)/6\). Bose symmetry of the exact polarization sum supplies six sectors, so \(w_d=w_a w_b(1-a)\) and \(\sum_d w_d=1/2\). A finite angular grid can have orientation error. We evaluate this specific rule and do not assume permutation invariance at finite resolution.

## 2. Where the digits were lost

**Identity.** For real simplex weights \(u_i\) with sum one, put \(\bar p=\sum_i u_i p_i\), \(t\in[0,1]\), \(\tau=1-t\) and
\[
 A=1-\sum_i u_i p_i^2,\qquad d_0=1-\sum_{i<j}u_i u_j(p_i-p_j)^2,\qquad
 \Delta=A-d_0=-\bar p^2,\qquad D=d_0+\tau\Delta .
\]
The variance identity gives the second endpoint without subtracting two quantities of order \(r^2\). Evaluate \(H_k=\int_0^1\tau^k D^{-1}d\tau\), \(J_k^{D}=\int_0^1\tau^k D^{-2}d\tau\). Using \(\Delta\tau=D-d_0\) yields
\[
 H_0=\frac{\log A-\log d_0}{\Delta},\quad H_k=\frac{1/k-d_0H_{k-1}}{\Delta},\qquad
 J_0^D=\frac1{A d_0},\quad J_k^D=\frac{H_{k-1}-d_0J_{k-1}^D}{\Delta}.
\]
Both endpoints must have positive real part. Integration by parts gives
\(\int_0^1t\log D\,dt=[\log d_0+\Delta(H_0-2H_1+H_2)]/2\).
At \(\Delta=0\) the moments are \(1/[(k+1)A]\) and \(1/[(k+1)A^2]\).

**Ordered numerator.** Write \(p'_i=p_i-t\bar p\). In the vertex use \(p'_2=\tau p_2-tu_1(p_1-p_2)\) and \(p'_1=p'_2+p_1-p_2\) in \(\not p'_2\not\epsilon\not p'_1\). In the triangle, the ordered factors \(1+\not p'_i\) in the basis \((1,\not p_1-\not p_3,\not p_2-\not p_3,\not p_3)\) have coordinates
\[
 (1,\delta_{i1}-tu_1,\delta_{i2}-tu_2,\tau).
\]
The common large momentum always carries \(\tau\). The 20 scalar monomials of total degree at most three can be integrated before multiplying the Dirac matrices in their original order. [The ball engine](ball_engine.py) instead expands the original \(t\) basis by inclusion and exclusion over the three slots. Both implementations share the supplied gamma matrices and diagram conventions. Agreement cannot exclude a shared normalization error.

**Series.** For \(z=\Delta/A\), the coefficient of \(z^n\) in \(AH_k\) is \(\int_0^1t^n(1-t)^kdt=1/[(n+k+1)\binom{n+k}{k}]\). Multiply by \(n+1\) for \(A^2J_k^D\). [The floating engine](stable_engine.py) retains 13 terms below \(|z|=0.05\), then 24 below \(0.15\), then uses the recurrence. Its extra branch has no assigned global floating error guarantee. [The analytic ball rule](finite_rule.py) encloses the entire moment. Below \(1/8\) it uses \(N=\lfloor(p+17)/3\rfloor+1\) terms at \(p\) bits. Each normalized coefficient of the original \(t\) moments and log series is bounded by one. Each real and imaginary tail is therefore bounded by \(8^{1-N}/7\) before the factors \(A^{-1}\) or \(A^{-2}\). Elsewhere it uses the analytic log identities. Unresolved denominators or branch tests stop evaluation.

### Six weighted samples

**Finite checks.** Use the same first radial Gauss node, one interior Dalitz point per scale and the three log panels of [the earlier probe](../P1inner/ball_probe.py). The angular coordinates are \(\psi=3\pi/(n+1)\), the Legendre root with zero-based index 4 and \(\phi=5\pi/n_\phi\). The two scales are \(0.721008272056845\) and \(1.043799543948948\). The respective vertex and triangle orders were \((6,9),(12,15),(12,15)\) and \((11,15),(22,26),(22,27)\). Each sample has 24 physical and \(8+3\cdot12=44\) single-momentum replacements at two loop orders. [All 816 complex terms](terms.json) overlapped at 144 and 224 bits and gave the same integer pairs. Switching to [analytic moments at 192 bits](series_check.json) changed zero pairs.

| Log panel [9,10] | Original maximum error in weighted \(J_2\) | Rearranged maximum | Physical components exceeding one coordinate allowance originally |
|---|---:|---:|---:|
| Node 1 | \(3.939\times10^{-11}\) | \(3.184\times10^{-19}\) | 24 of 24 |
| Node 2 | \(1.734\times10^{-11}\) | \(1.121\times10^{-19}\) | 24 of 24 |

An excess requires a lower bound above \(2^{-52}\) on at least one coordinate. Across the six geometries the largest rearranged complex discrepancy, including replacements, was below \(6.56\times10^{-19}\). These figures concern already weighted terms. A replacement at a single loop momentum need not vanish.

## 3. Ward checks and the independent box

**Mechanism.** Contracting a photon between two propagators uses \(S(p_1)(\not p_1-\not p_2)S(p_2)=S(p_2)-S(p_1)\). With \(\Lambda\) the vertex correction, \(G\) the two-insertion kernel and \(\epsilon\) a test vector, this gives the targets
\[
 \Lambda_{12}(p_1-p_2)=\Sigma_2-\Sigma_1,\quad
 G_{123}(p_1-p_2,\epsilon)=\Lambda_{23}(\epsilon)-\Lambda_{13}(\epsilon),\quad
 G_{123}(\epsilon,p_2-p_3)=\Lambda_{13}(\epsilon)-\Lambda_{12}(\epsilon).
\]
At \(r=22026\), the second scale and order 24, the two triangle defects fell from \(3.26,3.89\) in units \(10^{-11}\) to \(0.862,1.19\) in units \(10^{-14}\). The vertex still appeared to miss by \(1.51\times10^{-10}\). The subtraction on the right was inaccurate.

**Independent diagnosis.** Write \(s_i=p_i^2,\ h=p_2-p_1,\ \delta s=(p_1+p_2)\cdot h,\ \ell_i=\log(1-s_i)\). Reconstruct \(h\) from centered shifts. For \(|s_i|>2\), \(\Re(1-s_i)>0\), \(|\delta s/(1-s_1)|<1/2\), use \(\delta\ell=\log(1-\delta s/(1-s_1))\) and \(u=\delta s/(s_1s_2)\). In \(\Sigma(p)=2\not p\,L_1(s)-4L_0(s)\) the scalar integrals give
\[
 \delta L_0=(1-1/s_2)\delta\ell+u\ell_1,\quad
 2\delta L_1=(1-1/s_2^2)\delta\ell+u(1/s_1+1/s_2)\ell_1+u .
\]
Use \(2\not h L_1(s_2)+2\not p_1\delta L_1-4\delta L_0\). [The 192-bit check](self_energy.json) rebuilt \(p_2\) from exact dyadic \(p_1,h\). The difference and vertex errors were below \(2.31\times10^{-15}\) and \(4.20\times10^{-15}\). The mutual residual was \(5.33\times10^{-15}\). These maxima use four triples and eight directions. The difference formula rejects its small-momentum region.

**Integrated numerical evidence.** At \(\xi=4/5,\ y=(0.21,0.33,0.46)\) replace one polarization by its unit-scale momentum. The residuals below are absolute component maxima over all four legs. The radial map is \(r=t/(1-t)\), with Gauss integration in \(t\), Chebyshev second kind in \(\cos\psi\), Legendre in \(\cos\theta\) and \(2n\) periodic angles. Both inner orders equal \(m\).

| \((n_r,n,m)\) | Points evaluated | One-loop Ward | Two-loop Ward | One-loop box difference |
|---|---:|---:|---:|---:|
| (8,5,8), full | 2,000 | 2.53e−4 | 8.60e−4 | 2.03e−4 |
| (8,5,8), reflected | 720 | 2.53e−4 | 8.60e−4 | 2.03e−4 |
| (12,7,10), reflected | 2,688 | 2.07e−6 | 6.76e−6 | 1.34e−6 |
| (16,9,12), reflected | 7,200 | 1.10e−8 | 4.54e−7 | 7.28e−9 |

The [Feynman-parameter box](box_check.json) changed by \(4.85\times10^{-11}\) from order 8 to 12 and \(1.29\times10^{-14}\) from 12 to 16. The [unprojected grid](integrated_ward.json) had odd and imaginary maxima below \(9.22\times10^{-15}\) and \(2.14\times10^{-15}\). Reflected zeros are imposed. The two-loop physical tensor changed by \(4.37\times10^{-5}\) between the last grids, much more than the final Ward defect. Gauge compatibility alone gives no bound on transverse error.

## 4. Enclosing a complete finite sum

**Arithmetic bound.** Let \(U=2^{52}\). Require \(\sup_{b\in I}|Ub-k|\le1\) for the real ball \(I\) and integer \(k\). Failed gates stop the calculation. Complex terms have two coordinates and exact integer sums. With \(N\) samples per amplitude, \(e=2N/U\) suffices for either complex error. For accumulated centers \(c,d\) the stored interference uses the real integer dot product divided by \(U^2\). Multiplying by the positive enclosed weight and \(1/2304\) precedes one final gate per even component. For \(n_D^2\) Dalitz points the total charge is
\[
 B_{\rm arith}=\frac{12n_D^2}{U}+
 \sum_{d',\lambda\ {\rm even}}\frac{w_{d'}}{2304}
 \left[(|c|+|d|)e+e^2\right].
\]
Here \(c,d\) depend on the point \(d'\) and polarization \(\lambda\). Expanding the product with both errors proves the bound. A direct Acb sum over all 24 components independently checks the integer reduction of the same terms. The code rejects incomplete or repeated samples and checks parity before accepting the full rule.

**Reflection proof.** At real \(\xi\), all external vectors and weights are real. The ordinary gamma traces reduce to real metric contractions, with no \(\gamma_5\). The right-half-plane logs commute with conjugation. Reversing the Euclidean time coordinate thus conjugates each trace. Reflection perpendicular to the photon plane multiplies a trace by \((-1)^{n_z}\), where \(n_z\) counts normal polarizations. The other external vectors lie in the plane. The subtractions and the derivative preserve both transformations. The two involutions commute and preserve weights. There are 12 even components. For a pair of polar indices \(i,j\) numbered from zero to \(n-1\), keep \(2i<n,\ 2j<n\) with multiplicity
\[
 m_{ij}=(2-\mathbf1_{2i=n-1})(2-\mathbf1_{2j=n-1}).
\]
For even components gate \(m_{ij}\Re f\) once, where \(f\) is the weighted complex term. The weight and multiplicity are inside the enclosure. The amplitude cap becomes \(e=N_{\rm orb}/U\) for \(N_{\rm orb}\) representatives. This reduction applies to symmetric real grids. Complex continuation and a general nonplanar choice of polarization basis need separate arguments.

**Enclosed finite calculations.** Both tests use \(\xi=4/5,\ n_D=2\), four Dalitz points and the mapped radial rule above. The grid orders are \((n_r,n,m)\). Every full-grid term was evaluated at 144 and 224 bits with analytic moment tails. Both runs returned the same accumulated amplitudes in integer coordinates and the same final integers at each point. A third calculation at 176 bits used only reflection representatives. Each of its four partial densities overlapped the corresponding unprojected enclosure on each grid.

| Grid | Full / reflected points per Dalitz point | Direct sum, rounded for display | Integer numerator over \(2^{52}\) | Absolute integer error | Full arithmetic cap |
|---|---:|---:|---:|---:|---:|
| (2,2,4) | 32 / 8 | 0.000696392046710949 | 3,136,270,962,073 | \(3.99\times10^{-16}\) or less | \(1.070\times10^{-14}\) or less |
| (3,3,6) | 162 / 72 | 0.000129239386185886 | 582,042,451,464 | \(9.66\times10^{-16}\) or less | \(1.075\times10^{-14}\) or less |

[Direct results](finite_rule.json) and [reflected results](reflection.json) agreed on both final integer numerators. Equality of rounded integers between different reductions is incidental. The interval overlap and the separate error tests are the acceptance criteria. The grids differ by \(5.67153\times10^{-4}\). **No continuum density estimate or physical sign follows.** These deliberately small grids test arithmetic. They carry no quadrature certificate. In particular they use a different radial map from route A.

**Design consequence only.** For \(L\) panels, radial order \(n_r\), common polar order \(n\), and \(n_\phi\) periodic angles,
\(N_{\rm orb}=L n_r\lceil n/2\rceil^2 n_\phi\).
The full upper bounds and orders of Update 4 can be retained since the exact sum is identical.

| Abscissa | Full count | Reflected count | Count over all Dalitz points | Old amplitude charge | Reflected amplitude charge |
|---|---:|---:|---:|---:|---:|
| 1 | 1,182,720 | 295,680 | 29,568,000 | \(5.253\times10^{-10}\) | \(6.566\times10^{-11}\) |
| 2 | 2,716,560 | 745,360 | 125,965,840 | \(1.207\times10^{-9}\) | \(1.656\times10^{-10}\) |

Charges are rounded upward. No production abscissa was integrated. This is a count of evaluations. It excludes adaptive precision, internals, overhead and machine timing. The full cost remains unknown.

**Check on the actual log panels.** [Nine isolated orbits](panel_orbits.json) span the six original geometries and three extra central-angle cases on the second high panel. At 192 bits all 29 explicitly computed members overlapped the predicted time and plane reflections, for all 24 physical polarizations at both loop orders. The nine reduced sums passed all 216 real gates. Individual evaluations of the 24-component Python ball tensor took 0.31 to 0.99 process CPU seconds, rounded outward. This is a small timing sample with other work active. It gives no production runtime guarantee.

**Conditional budget.** [The recalculation](budget.json) retains the prior outer, vertex, triangle and Dalitz charges. The analytic ball version encloses the series tail inside each gate. If every orbit passes, the common amplitude errors \(e_1,e_2\) are therefore the respective outer errors plus \(N_{\rm orb}/U\), with vertex and triangle errors added to \(e_2\). Let
\[
 A_i=\frac1{2304}\sum_{d,\lambda\ {\rm even}} w_d|\widehat J_{i,d\lambda}|,\qquad
 R=T-B_{\rm Dalitz}-12n_D^2/U-e_1e_2/384 .
\]
Here the hats denote measured integer centers scaled by \(U^{-1}\), \(T\) is the earlier design target and \(B_{\rm Dalitz}\) its separate quadrature charge. The cross term uses \(12\sum w_d/2304=1/384\). The test is the **joint** inequality \(e_2 A_1+e_1 A_2<R\). No amplitude arithmetic term is charged twice.

| Node | \(e_1\) upper | \(e_2\) upper | \(R\) lower | \(A_1\) intercept, approximate | \(A_2\) intercept, approximate |
|---|---:|---:|---:|---:|---:|
| 1 | 0.0000266440 | 0.002375359 | \(2.90301\times10^{-7}\) | 0.000122214 | 0.0108956 |
| 2 | 0.003189271 | 0.036108969 | \(1.20488\times10^{-4}\) | 0.00333681 | 0.0377794 |

Each intercept assumes the other amplitude is zero. Using both intercepts at once exceeds the allowance. The target comes from a planning estimate. The measured \(A_i\) and both physical endpoint tests remain unknown. These conditional charges exclude use of a plain binary64 replacement.

## 5. Revisiting the tail search

**Numerical evidence.** [The repeated search](search.json) uses the same 26 radii from 0.1 to \(10^4\), 13 directions, 24 polarizations, four scales, four Dalitz points and two inner order pairs. Let \(h_r=\sqrt{1+r^2}\), \(G_r=(1+\log h_r)/h_r^6\), and let \(f_2^+\) denote the half-sum of the two-loop integrand at \(P\) and \(-P\). Use [the retained \(C_2\)](../P0b/conclusion.md) and the ratio \(|f_2^+|/(C_2G_r)\). No sampled ratio exceeded one in 259,584 comparisons.

The original binary64 maximum was 0.00194147533. Its geometry gives 0.000193410561434 in 192-bit arithmetic. The rearranged binary64 search has a different maximum at \(\xi=0.721008272056845\), \(y=(0.979,0.020,0.001)\), \(r=1.584893192461114\), flattened component 15 in zero-based order. At that geometry the enclosed ratios at orders \((16,10),(24,16),(32,22)\) round to 0.00103085973006828. [The peak data](tail_check.json) include all 24 components for both geometries. The stored direction is normalized again inside the ball computation. The enclosures apply to these finite rules. They do not establish a supremum or replace the analytic tail proof.

## 6. Reproduction and release conditions

**Local dependencies.** Windows x64, CPython 3.13.7, NumPy 2.5.4, SciPy 1.18.1, python-flint 0.9.0, mpmath 1.3.0 and pytest 9.1.1. Use the checkout and input hashes in the result record. Commands below start at the repository root with the pinned environment active. Python workers handle numerical chunks only. Both quadrature drivers and the reflection test use four workers. Running the commands regenerates this directory's numerical evidence.

~~~powershell
$env:OPENBLAS_NUM_THREADS = '1'
$env:PYTHONUTF8 = '1'
$folder = 'research/astra_audit_2026_12_15/P1validation'
foreach ($script in 'validate_terms','series_check','self_energy','ward','box_check','finite_rule','reflection','panel_orbits','budget','tail_check') {
    python -B "$folder/$script.py"
    if ($LASTEXITCODE -ne 0) { throw "Failed numerical check in $script" }
}
python -B -m pytest -q -p no:cacheprovider research/astra_audit_2026_12_15/test_round.py research/astra_audit_2026_12_14/test_audit.py "$folder/test_validation.py" tests/test_o4_engine.py
~~~

**73 focused tests passed.** Tests include direct high-precision integration near the series switches, noncommuting tensor order, sign of the Hermitian product, broken momentum conservation, missing and duplicated samples, oversized balls, failed branch conditions, all 44 Ward keys, both full-grid reductions, central log-panel angles and the joint budget. The validation scripts neither edit the shared engine nor initiate the production calculation. Floating outputs and process timings may vary.

**Release conditions.** Review the common gamma, subtraction and mass conventions independently. Require coverage of the actual log-panel grid, use outward enclosures through each reflection orbit and reject failed gates. Retain the separate quadrature and tail charges. Recompute weighted absolute amplitudes and both endpoint inequalities at measured centers. Check convergence by varying radial, angular, inner and Dalitz orders separately. The broader spectral budget, higher-order assumptions and physical sign remain open. Production requires a separate decision.
