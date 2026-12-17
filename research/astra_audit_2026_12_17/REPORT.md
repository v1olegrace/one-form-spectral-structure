# Fewer azimuths for the same real density

17 December 2026 · Viole LaPlace · Symmetry analysis

**Recommendation.** Review the inversion first, then use the four already aligned isosceles representatives. This keeps the original frames, one-loop table and conservative arithmetic allocation. The other two isosceles points save about 1.74 additional projected hours but require a frame change. Production is on hold.

| Method at \(x=1\) | Outer evaluations | Estimated hours on ten workers |
|---|---:|---:|
| Saved fourfold schedule | 1,411,720 | 36.55 |
| Add inversion | 705,860 | 18.27 |
| Also fold four aligned mirrors | 571,452 | 14.79 |
| Also rebuild the other two frames | 504,248 | 13.04 |

**Evidence.** Counts checked offline against the saved integers. Times are scenarios at unchanged costs per representative. No new timings, engine evaluations or density enclosures. The algebra below concerns the exact-inner tensor of [ball_engine.py](../astra_audit_2026_12_15/P1validation/ball_engine.py), lines 27–173. A production implementation has not been validated.

## 1. Why the antipode works

Use \(\hbar=c=m_e=1\), metric \(+---\), \(x=\sqrt{q^2}/m_e=1\), outgoing positive-energy photon momenta \(k_i\) normalized by their sum \(q=(1,\mathbf 0)\). For a three-bit subset \(b\), write \(K_b=q/2-\sum_{i\in b}k_i\), \(p_b=P+xK_b\) and \(P=(iP_4,\mathbf P)\) with real Euclidean coordinates. Let \(f_\lambda(P)\) denote the **unweighted**, fully ordered, subtracted two-loop integrand for the physical polarization tuple \(\lambda\), with the internal parameter integrals performed exactly. The integrands, integration variables and reported errors use electron mass units.

**Derived for the stated routing.** At fixed \(P\), \(f_\lambda(-P)=f_\lambda(P)\). No shift of a divergent integral is needed. Indeed \(K_{7-b}=-K_b\), so \(p_{7-b}(-P)=-p_b(P)\). Reverse the loop word \((0,a,b,c)\) to \((0,c,b,a)\). The line after slot \(o\) is mapped to slot \(3-o\) with complementary mask. A consecutive block of \(L\) lines starts at \(4-L-o\bmod4\) in the reversed word.

| Insertion | \(L\) | Offset map | Allowed slots |
|---|---:|---|---|
| Self-energy or mass derivative | 1 | \(3-o\) | all four |
| Vertex | 2 | \(2-o\) | all four |
| Triangle | 3 | \(1-o\) | \(0\leftrightarrow1\) |

The bare trace is cyclic. Define \(\mathcal C(X)=C X^T C^{-1}\) with \(\mathcal C(\gamma^\mu)=-\gamma^\mu\). This linear operation reverses products and preserves traces. In particular \(S(p)=(1+\not p)/(p^2-1)\) maps to \(S(-p)\), and \(-Sx\not K S\) maps to the same expression at reversed momentum and shift. The self-energy insertion \(S(2t\not p-4l)S\), for scalar moments \(t,l\) of \(p^2\), transforms likewise.

For an insertion on several lines, reverse the exact simplex weights along with the line order. The average momentum changes sign, while its square, the weighted sum of squares, scalar moments and the measure are unchanged. In the vertex the three-slash terms reverse, the scalar linear in momentum changes sign, and the single external slash changes sign. Thus the reversed vertex has one external minus sign. In the triangle the outer factors exchange, the middle factor reverses in place, and both photon slashes change sign. The map \(X\mapsto\gamma^\mu X\gamma_\mu\) commutes with \(\mathcal C\). The two linear end terms exchange and the middle contraction maps to itself with reversed labels. Each complete trace therefore has four external signs and net sign \(+1\). This applies separately to the active and zero-scale traces and to the \(5x\partial_x J_1/8\) term. The six words are closed under reversal.

**Boundary of the proof.** The triangle map \((a,(1-a)b,(1-a)(1-b))\) singles out the first slot. A finite product Gauss rule in \(a,b\) need not be invariant under reversing the three slots. Fold the exact-inner sum first. Do not demand equality of raw finite Duffy evaluations at antipodes.

## 2. The angular rule and its stabilizers

Use zero-based indices \(i,j,a\) for the polar angle \(\psi\), polar cosine \(c\), and azimuth \(\phi\). The two polar orders are \(p\). Keep the **original** periodic order \(m\), both orders even. With radial Gauss coordinate \(u\), log panel lower endpoint \(\ell\), and Gauss weights \(w_u,w_c\),

\[
 r=e^{\ell+(1+u)/2},\qquad
 \psi=\pi(i+1)/(p+1),\quad \phi=\pi(2a+1)/m,\qquad
 w=\frac{r^4 w_u\sin^2\psi\,w_c}{(p+1)m}.
\]

This follows from \(d^4P_E/\pi^2\), the log interval factor \(1/2\) and the periodic factor \(2\pi/m\). For real external inputs the time reflection \(i\mapsto p-1-i\) conjugates the trace because vector traces reduce to real metric contractions and the scalar moments respect conjugation on the positive-real-part denominator domain. The plane reflection \(j\mapsto p-1-j\) acts by \((-1)^{N_z}\), where \(N_z\) counts external normal polarizations. Retain only even tuples. The antipode flips both polar indices **and** shifts \(a\) by \(h=m/2\). Combining these actions gives \(8w\Re f_\lambda\) for \(i,j<p/2,\ a<h\). No element of this eightfold orbit is duplicated.

**Second reflection.** Set \(y_i=(q-k_i)^2/q^2\). When \(y_2=y_3\ne y_1\), the chosen axes put photon 1 on \(+x\) and photons 2 and 3 at opposite \(y\). Reflection of the spatial \(y\) coordinate permutes 2 and 3. The parent Cartesian polarization \(d=0,1,2\) has signs \(+,-,+\). Real photon index 0 is the unchanged normal, while index 1 is the in-plane transverse vector \((-n_y,n_x,0)\) for photon direction \(\mathbf n\), giving a minus sign under the reflection. For \(\lambda=(d,b_1,b_2,b_3)\) put

\[
 \sigma\lambda=(d,b_1,b_3,b_2),\qquad
 s_\lambda=(-1)^{[d=1]+b_1+b_2+b_3}.
\]

Relabeling photon masks and words in the sum gives \(f_\lambda(R_yP)=s_\lambda f_{\sigma\lambda}(P)\). On the half-grid the partner is \(h-1-a\). For a distinct pair use \(8w\Re(f_\lambda+s_\lambda f_{\sigma\lambda})\) once. For \(2a=h-1\) use **only** \(8w\Re f_\lambda\). This fixed sector occurs for \(m=2\bmod4\). The retained count is \(\lceil m/4\rceil\). Doubling an individual tuple can corrupt interference.

**Frame choice.** [simplex.json](../astra_audit_2026_12_16/simplex.json) has aligned zero-based rows 2–5. Rows 0 and 1 have \(y=(a,a,c)\) and can use \((c,a,a)\) after sorting. Preserve total orbit weights. Rebuild both the [one-loop values](../astra_audit_2026_12_16/one_loop.py) and two-loop geometry for those rows. Recompute the weighted absolute one-loop mass \(A_1\) and density gate in [simplex.py](../astra_audit_2026_12_16/simplex.py) and [schedule.py](../astra_audit_2026_12_16/schedule.py). The Cartesian pair's sum of absolute values may increase by up to \(\sqrt2\) under a rotation even when the contraction is invariant. Rows 6–9 are scalene.

## 3. Error transport

First bound the original full outer rule on the exact-inner integrand. Its quadrature orders, radial limits and analytic tail are unchanged. The fold is an algebraic equality for that rule. Then approximate the inner integral on each retained representative. If a uniform pointwise inner error bound for every physical component is \(E(P)\) with the same bound along an orbit \(O\), the change in one component is at most

\[
 \sum_O |O|\,w_O E(P_O).
\]

All actions are signed permutations or conjugations, all weights positive. The same reasoning applies to the existing panel majorant after factoring out its positive angular mass. The [inner proof](../astra_audit_2026_12_15/P1inner/conclusion.md) uses only radius and uniform polarization bounds at real outer points. Do not multiply a panel-integrated charge by its mass twice.

Apply [quantize](../astra_audit_2026_12_15/P1inner/rounding.py) **once per reconstructed component per orbit**. With \(U=2^{52}\), the allowed error per two-loop component at a Dalitz point is the retained count there divided by \(U\). Keeping the old \(141172/U\) is conservative. Use exact integer accumulation, then enclose each one-loop product with orbit weight divided by 2304. Keep \(120/U\) for the final 10 by 12 real gates. Recompute unresolved inputs at higher precision or stop. The original analytic bounds, branch checks, mass shift, rational Dalitz defect and high-degree tail remain prerequisites.

## 4. Offline acceptance and remaining work

Run from the checkout root with Python 3.10+ and the standard library.

~~~powershell
python -I -S -B research/astra_audit_2026_12_17/orbit_plan.py
~~~

[Checker](orbit_plan.py) reads only the three saved JSON files and prints hashes, counts and conditional timings. It checks all six reversed words and offsets, 12 signed tuples, even azimuth orders 2 through 64, stabilizers, frame choices, all 11 production-design panels and the timing means. It imports no engine. Its helper expects **already weighted real** entries for all even keys. Use the original \(m\) for the weight and angle. A changed input hash requires review.

The old [sample](../astra_audit_2026_12_16/timing.py) measured one deterministic angular and radial choice per panel and Dalitz point at 144 bits. The 22 higher-precision checks reused points. The 36.55 h estimate is \(\sum_\ell N_\ell\bar t_\ell/(10\cdot3600)\) for panel counts across all points and mean elapsed seconds per job. The alternative 40.73 h extrapolates startup-inclusive elapsed time with a different panel mix. These are not confidence limits. Schedule short, uniquely identified chunks across panels and radii to reduce idle time.

**Validation criteria** compare folded and unfolded small rules on a scalene point, an aligned point and a rebuilt point. Include both \(m=4k\) and \(m=4k+2\), a sign-changing tuple, both triangle placements, subtraction and derivative. Compare against a slot-symmetric inner reference or enclosures carrying both inner errors. Raw finite Duffy overlap is insufficient as a general criterion. Check every integer gate and reject duplicate or missing indices. Preserve the fourfold fallback. No such engine tests were run here.

For a reversal-symmetric **reference** use triangle weights \(((1-a)b,a,(1-a)(1-b))\) with Jacobian \(1-a\). Reversal exchanges the outer slots by \(b\mapsto1-b\), an exact permutation of a symmetric Gauss rule. Use the same parametrization in both test arms. The proposed production fold needs no change of triangle variables.
