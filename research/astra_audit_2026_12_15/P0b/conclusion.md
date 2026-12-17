# P0b · The paired-tail constant

**Conclusion for review** — Keep 3, 1 and 2400 in Update 2, Sections 3–4. The missing step is to subtract a product of negatives. The argument below applies to ordered and interleaved matrices without replacing those matrices by commuting variables. The real tail is sufficient for route A.

Use the conventions of Update 2, Sections 2–4, \(h=\sqrt{1+r^2}\), \(D=(1-\sin\theta_0)^{-1/2}\), \(Q=xD e^\eta/2<1\), and \(G=(1+\log h)/h^6\). In the coordinates after pulling back the inner loop, let \(A_i=S_z(P)\), \(B_i=-S_z(-P)\) for the three unshifted long lines. Keep all interleaved factors in their original slots and bound them separately by multilinearity. After extracting their norms, the trace without its dimension factor is a trilinear contraction \(T\) of norm at most one. Then
\[
2L_e=T(A_1-B_1,A_2,A_3)+T(B_1,A_2-B_2,A_3)+T(B_1,B_2,A_3-B_3).
\]
Each undifferenced slot costs \(D/h\) and each difference \(2D^2/h^2\) from \(S_z(P)+S_z(-P)=2I/(1+z^2r^2)\). Thus \(\|L_e\|\le3D^4/h^4\). The odd part is half the difference of the original products. Each costs \(D^3/h^3\), giving \(\|L_o\|\le D^3/h^3\) directly. A termwise expansion of the products loses this cancellation.

At \(n=3,k=d\), translate to \(v=q+P\) separately for each sign. The short product is independent of that sign. With \(j=3+d\ge5\) and \(F_\pm=|v\mp P|^{-2}\), the half-sum is \(F_eL_e+F_oL_o\).
Since \(|F_o|\le F_e\,2h(v)/h\), use \(K_j\le2/h^2\) and \(K_{j-1}\le2(1+\log h)/h^2\). The two costs are \(3\cdot2=6\) and \(1\cdot2\cdot2=4\) in units \(W D^8Q^dG\) before trace, spin and index sums. Half-summing the two translated kernels changes no convolution bound.

For \(m=3-n\), \(k<m\), remove the remaining Taylor jet in the common momentum to degree \(m-k-1\). A self-energy line at \(k=0\) differentiates twice, giving \(2(1-t)\) times the ordered product. With one shift insertion it differentiates once, with either side of the insertion available, yielding two ordered products. For the vertex at \(k=0\) there are two differentiated-line choices and no factorial. Equivalently \(\binom2m\binom mk(m-k)=2\) for all three pairs. The bound on \(\int K_3(tr)dt\) costs four, so eight suffices. For \(k=m,m+1\) the \(K_3,K_4\) bounds cost at most four and two. For larger \(k\), \(\ell=6-n\), the power \(\ell+d-k+2\) is at least six outside the exceptional case. Thus ten covers every case. Summing \(W=\binom{n+k-1}k\binom{\ell+d-k-1}{d-k}\) by convolution gives \(\binom{d+5}5\).

The six orientations have four self energies, four vertices and two triangles each. Four internal index choices cancel the factor \(1/4\) in the norm bound. The trace costs four. Thus \(6(4+4+2)\times4\times10=2400\). The mass conversion after differentiation costs \((5/8)24=15\) times the differentiated series. For \(S_b(Q)=((1-Q)^{-b}+(1+Q)^{-b})/2-1\) the proposal is
\[
 C_2=e^{4\eta}[2400D^8S_6(Q)+15D^4 Q S'_4(Q)] .
\]
All momenta are in electron pole masses. Route A uses this only at \(D=1,\eta=0\). Integrating the large tail gives \(C_2(U+3/2)e^{-2U}\) as an upper bound for \(r\ge e^U\). For the finite panels use R(d). The selected orders are replayed by paired.py. The independent enclose.py uses 16 covering Arb cells per panel, including the radial ellipse extension, and 90 geometric subdivisions plus the initial interval in the inner bound. This bypasses binary64 cell indexing.

**Search scope** — search.json contains per-radius maxima across thirteen directions and 24 polarization configurations. Four real configurations, four scales, two pairs of inner orders and 26 radii give 259,584 paired evaluations. The maximum from the shared binary64 engine is 0.00194147533. Its high-radius cancellation makes it a poor estimate. For that same normal polarization peak.json gives 0.000193410562 in 192-bit balls at three resolutions. The latter is a check of that configuration only. Neither search proves the inequality. No ratio above one was observed.
