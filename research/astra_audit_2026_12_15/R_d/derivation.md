# Independent review of Lemma R(d)

15 December 2026. This is an open review of the engine and the proposed function, independent of the other verifier's output. I read the specified Opus implementation and first review note. I have not read any file in the separate blind-verifier directory. This document is the pre-comparison conclusion.

**Verdict for the inequality** — PASS_WITH_ASSUMPTIONS for both physics and mathematics. The pointwise majorant in the body of §R(d) follows for the exact inner integrals in this representation. A finite radial interval is essential for this use. I do not endorse using its large-radius integral to infinity. I give a separate caution on how interpolation cells are selected.

## Objects and lower bounds

Use the conventions of reproducibility/o4_two_loop_numeric.py lines 1–25 and 44–67. Set the electron mass to one and use natural units. Minkowski contractions have signature \(+---\). Euclidean squares are complex bilinear. Write \(N(v)=|\Re v|+|\Im v|\) with Euclidean real-vector norms, \(h^2=1+\rho^2\), external scale \(y=x\) or zero, and \(K_i=(\mathbf K_i,-iK_{i0})\) with \(N(K_i)\le1/2\). Real spatial unit polarizations have slash norm one. For Hermitian Euclidean gamma matrices the real slash has operator norm equal to the real length, so the complex slash is bounded by \(N\). The triangle inequality bounds scalar products with any real unit polarization by the same function. All subsequent norms are operator norms.

Let \(p_i=P+yK_i\), \(\bar p=\sum u_i p_i\), with real simplex weights. Completing the square gives \(D=A-tB=1+\tau\bar p^2+y^2V\), \(A=1+\sum u_i p_i^2,\ B=\bar p^2,\ \tau=1-t\). For self energy take \(\tau=t,V=0\). For the vertex and triangle \(V=-\sum_{i<j}u_i u_j m_{ij}^2\), where \(m_{ij}^2=-(K_i-K_j)^2\) is in \([0,1]\). Three consecutive masks have at least one null gap. The remaining two edges share one endpoint of weight \(v\), hence \(0\le -V\le v(1-v)\le1/4\).

For a radial sector with half-angle \(\alpha<\pi/4\), completing the square in \(\rho\) costs at most \(Q(K)=(|\mathbf K|^2\sin^2\alpha+K_0^2\cos^2\alpha)/\cos(2\alpha)\). Indeed the linear cross term uses components of the same real unit direction. For the angular strip let \(P/\rho=A_0+iB_0\), \(A_0\perp B_0\), \(|A_0|\le\cosh\beta,\ |B_0|\le\sinh\beta\). Completion costs at most \((\sinh\beta|\mathbf K|+\cosh\beta |K_0|)^2\le Q(K)=\cosh(2\beta)(|\mathbf K|^2+K_0^2)\). In both cases \(Q(\Delta K)\ge m_{ij}^2\). The variance identity then gives \(Q(\bar K)-V\le\sum u_iQ(K_i)\). Since \(\tau\le1\) this proves the two positive floors \(F\) in rot_lemma.py lines 20–52.

Let \(N_P\) be the program's upper bound on \(N(P)\), \(c=\cos(2\alpha),m=1\) or \(c=1,m=\cosh\beta\). Define \(R=c\rho^2-m\rho y-y^2/4\). Direct estimation gives
\[
 \Re D\ge g(\tau)=\max(F,1-y^2/4+\min(R,\tau R)),\qquad
 |D|\le U(\tau)=1+\tau(N_P+y/2)^2+y^2/4 .
\]
For single denominators \(V=0,\tau=1\), improve the first bound to \(\max(F,1+R)\). The numerator has norm at most \(1+N_P+y/2\). The alternate Neumann bound uses \(s_c/(h-s_c y/2)\), where \(s_c=(1-\sin\alpha)^{-1/2}\) by normality or \(e^\beta\) by spin conjugation of a real unit direction. It is safe to take the smaller **upper endpoint** of the two bounds. For an interval containing both signs of \(R\), using its lower endpoint without multiplying by \(\tau\) is conservative.

## Numerators and powers of the long propagator

References are to the engine's sigma_R, vertex_R and g_function at lines 128–136, 162–181 and 229–281. Set \(p=N_P+y/2\), \(b=\tau N_P+y\), \(f=1+b\), and \(L=\max(\log U,-\log g)+\pi/2\). The principal logarithm is analytic on the right half-plane. The triangle and vertex share \(p_i-t\bar p=\tau P+y(K_i-t\bar K)\), of slash norm at most \(b\). This regrouping must precede taking absolute values. In the following integrals \(d\tau\) runs from 0 to 1.

1. Self energy. The two logarithmic moments carry \(2\tau\not p\) and \(-4\), giving \(S=\int(2\tau p+4)L\,d\tau\).
2. Vertex. Expanding \((\not p_2-t\not{\bar p})\not e(\not p_1-t\not{\bar p})\) gives the four matrix coefficients of X, including both mixed \(u(1-u)t^2\) terms. The scalar Y is \((p_1+p_2-2t\bar p)\cdot e\). The logarithmic term is \(\int t\log D\,dt\) since \(\int t\,dt=1/2\). The explicit subtraction costs one. Thus
\[
 V_*=\int(2b^2+8b+2)/g\,d\tau+2+2\int(1-\tau)L\,d\tau .
\]
3. Triangle. The cubic numerator is the ordered product of three shifted numerators with two unit slashes. Its denominator is \(D^2\). The other three terms each contain one shifted numerator, \(t/D\), and two slashes. For \(\mathcal K(X)=\sum_\mu\gamma^\mu X\gamma_\mu\) each gamma matrix is unitary up to a phase, giving \(\|\mathcal K\|\le4\), with equality on the identity. The inner map with factor \(1/2\) thus costs two. The three terms total \(1+1+2=4\). The outer map costs four. The simplex area is \(1/2\). Hence
\[
 G_*=4\int\left[f^3/(2g^2)+4(1-\tau) f/(2g)\right]d\tau .
\]

## Trace, renormalization and implementation

On a positive-energy on-shell spinor in pole-mass units, the two moments of the self energy reduce to \(\int_0^1\log(1-t)dt=-1\) and \(\int_0^1t\log(1-t)dt=-3/4\). The operator gives \(2(-3/4)-4(-1)=5/2\). The internal loop normalization divides by four. In the convention \(S^{-1}=\not p-m-\Sigma\), the zero-subtracted mass parameter is \(m=m_e[1-5a/8]+O(a^2)\), \(a=\alpha/\pi\). The four-current amplitude has mass dimension zero, so at fixed physical momenta its argument becomes \(x(1+5a/8)\). This fixes the plus sign and the derivative factor. Finite common wave-function and vector-current changes cancel by the Ward identity in the complete sum.

The layout at engine lines 404–435 has four self energies on five propagators, four vertices on four and two triangles on three. Each of the six permutations occurs once. The trace costs four, cancelled by the common \(1/4\). Subtraction by the zero-shift term costs a second sum evaluated at its own propagator bound \(\sigma_y\). Differentiating one of four unrenormalized one-loop propagators gives \(-S x\not K_i S\) in the engine convention. Its norm costs \(x\sigma_x^2/2\). Thus \(6\cdot4\cdot4/2=48\). The mass conversion belongs to the one-loop trace and carries no extra quarter. With the engine's finite conversion \(+5/8\) the bound is
\[
 B_2=6\sum_{y=0,x}\left(4\sigma_y^5 S_y+4\sigma_y^4 V_{*,y}+2\sigma_y^3G_{*,y}\right)
   +30x\sigma_x^5 .
\]
The absolute bound cannot determine the sign of the finite mass conversion. It uses the scheme of the engine. The input coefficient is checked separately against the mass convention in the design. At zero shift the derivative vanishes. The bounds do not enforce cancellation at zero and need not vanish there.

The envelope integrals are upper sums. On each cell use \(g\) at its left end, \(U,b,\tau\) at the right and \(1-\tau\) at the left. The dyadic breakpoints chosen from midpoints are legal since the grid is just a partition including 0 and 1. Check increasing order. Ball upper endpoints are required. The helper that selects the larger lower endpoint is only used as a lower bound. The proof concerns exact inner functions at real Dalitz kinematics and one complex angular or radial parameter at a time. It does not certify the evaluation of the engine in NumPy.

**Separate implementation risk** — In rot_design.py, conversion of the region angle, the lower panel edge and its cell index through binary64 is not by itself an inclusion proof. A point infinitesimally below a grid boundary can round to the next index. Revalidate the selected rules with exact decimal angles and overlapping cells whose inclusion is tested in Arb. This issue leaves the analytic inequality above unchanged.

**Falsifier** — A reproducible exact-inner component exceeding \(B_2\) at positive floor invalidates the claim. A floating discrepancy requires increasing the inner orders and precision and localizing the diagram before treating it as a counterexample. The physical sign and complete on-shell renormalization of QED remain outside this result.
