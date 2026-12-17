# Panel orders and the arithmetic contract

## Keep the common momentum

For the detailed input conventions see the R(d) review. At real outer nodes let \(r=|P|\), \(h=\sqrt{1+r^2}\), shifts \(b_i=xK_i\), \(\lambda=x/2\), \(\tau=1-t\), \(d=\delta\), \(z=1+2d\). On a single continued simplex parameter, \(\sum |u_i|\le z\). The convex interpolation proof and the lower bound of Update 2, Section 5 give
\[
 \Re D\ge cH^2,\quad H^2=1+\tau r^2,\quad
 c=\min(1-\lambda-2\lambda(1+\lambda)d,\ 1-\lambda^2 z^2)>0 .
\]
The Bernstein ellipse on the unit interval has maximum distance \(d=(\rho-\rho^{-1})/4\) to the segment. This follows by writing its point as \((1+\cos(\theta+i\log\rho))/2\) and comparing it to \((1+\cos\theta)/2\). The two-component Cauchy inequality gives
\[
 \| \not p_i-t\not{\bar p}\|\le\tau r+B\le W H,\quad
 \|1+\not p_i-t\not{\bar p}\|\le Z H,\quad
 B=(1+z)\lambda,\quad W^2=1+B^2,\quad Z^2=1+(1+B)^2 .
\]
The common \(P\) term is multiplied by \(\tau\) exactly, even for complex simplex weights. Taking separate norms too early loses this factor. The three-line numerator divided by \(D^2\) now costs \(Z^3/(c^2H)\) and the single-line contractions cost \(4Z/(cH)\). Integrate \(H^{-1}\) exactly to get \(2/(1+h)\). For the vertex use the regrouped X and Y of R(d). For panel upper radius \(R\), put \(L=\log[(1+z(1+z)(R+\lambda)^2)/c]+\pi/2\). Including the collapsed Jacobian bound \(1+d\), the two sufficient tensor bounds are
\[
 \|\Lambda\|\le V=(2W^2+8W+2)/c+2+L,\qquad
 h\|G_{\rm triangle}\|\le T=8(1+d)(Z^3/c^2+4Z/c).
\]
The factor four from the outer Dirac map is included in \(T\). A unit log panel has radial weight \(2r^4\), and the remaining long propagators cost \(A/h\) each for \(A=(1-\lambda)^{-1}\). Include both shifted and zero traces. The triangle has two telescoping coordinate errors. With \(D_R=R^4/(1+R^2)^2\), the normalized Gauss errors use prefactors \(96 D_R A^4 V\) and \(96 D_R A^3 T\). The factors are \(2\cdot2\cdot24\) and \(2\cdot2\cdot12\cdot2\) respectively. Multiply each by \(4\rho^{-2n}/(1-\rho^{-1})\), \(\rho=2d+\sqrt{1+4d^2}\). Require less than \(\epsilon_2/(8\cdot14)\) per panel and class. The script multiplies each prefactor by 14, compares to \(\epsilon_2/8\) and divides the final charge by 14.

Read orders.csv in increasing log radius. Columns legacy use the previous inequalities at the new fixed steps. Columns fixed use the regrouping at those same steps. Columns step, vertex and triangle report the first minimizer of the new proxy per panel. Either the fixed or selected orders fit, with the same sum of proxy costs in this run. Only the selected bounds enter layers.json. There is no time estimate.

## Charging the series and arithmetic

The program imports the separate thirteen-term small-argument error bound of Update 2. On \(|B_{\rm moment}/A_{\rm moment}|\le1/20\) the normalized scalar tails of \(I_k,J_k,T,L_0\) are bounded by \(q^{13}/[14(1-q)], q^{13}/(1-q), q^{14}/[14\cdot16(1-q)],q^{14}/[14\cdot15(1-q)]\), respectively, with \(q=1/20\). The vertex and triangle order estimates apply to the analytic integrals before the branch switch. Add the truncation at real discrete nodes by positive weights. No analyticity of a piecewise implementation is assumed.

A finite arithmetic bound is provided for an explicit alternative to silently accepting the ordinary NumPy output.

1. At one outer sample, enclose the complete weighted contribution, including \(2r^4\), all radial and normalized sphere weights, the exact decimal external scale, Dalitz point, polarization, subtractions, integrals and mass derivative. Compute with outward balls. When the small-series test is uncertain use the analytic formula if its divisors exclude zero. Escalate precision on a failed branch or enclosure. The series truncation just described is charged separately.
2. In rounding.py return an integer \(k\) for each real coordinate only when its ball \(I\) satisfies \(\sup|2^{52}I-k|\le1\). Otherwise raise an error and recompute from the original inputs at higher precision. Sum with unbounded integers. The complex amplitude error over \(N\) outer terms is at most \(2N\,2^{-52}\) by the triangle inequality. This covers the rounded quadrature inputs too when evaluated as balls. Plain floating results cast into balls do not qualify.
3. For the final amplitude product use the integer dot product divided by \(2^{104}\). Include the exact prefactor \(2/4608\), enclose the Dalitz weight, then apply the same real gate once per even component and point. The additional error is at most \(12n_D^2\,2^{-52}\). Use the exact rational sum in the endpoint test. Bound the weighted sums of absolute amplitudes with outward upper endpoints. Require a fresh test of both endpoints at the computed centres. The proxy fractions in layers.json are advisory only.

The implementation in ball_probe.py evaluates one all-normal component with exact Gauss nodes and weights enclosed independently at 144 and 224 bits on panels starting at \(-4,0,9\) for each of the first two abscissas. The two precisions agreed on all returned integers for these samples. The demonstration of the last gate uses only isolated terms, not a physical density. A fixed 144-bit precision is not guaranteed sufficient at every point. Production, all polarization components and their final sums are outside this run.

## A genuine loss of precision

The raw engine loses digits on the two high-radius samples. cancellation.py keeps the same binary64 external geometry as exact dyadics for the reference. It replaces only the triangle. Write \(D=d+\tau\Delta\), \(d=1-\sum_{i<j}u_i u_j(b_i-b_j)^2_M,\ \Delta=A_{\rm moment}-d\), with Minkowski square. Use
\[
 H_0=\log(A_{\rm moment}/d)/\Delta,\quad
 H_n=(1/n-dH_{n-1})/\Delta,\quad
 J_0=1/(A_{\rm moment}d),\quad J_n=(H_{n-1}-dJ_{n-1})/\Delta .
\]
These are the real-interval moments of \(\tau^n/D\) and \(\tau^n/D^2\). Take a difference of right-half-plane logarithms. Expand the numerator in \(b_i-\bar b+\tau(P+\bar b)\), taking differences before adding the common momentum. The one-line contractions use \(H_j-H_{j+1}\). This avoids forming small differences between large nearly equal integrated tensors. The demonstration is restricted to \(|\Delta|>100\) with the stated geometries. It supplies no general error guarantee for binary64. Use series or subdivision near \(\Delta=0\). The two observed errors fell from \(3.94\,10^{-11},1.73\,10^{-11}\) to \(1.14\,10^{-18},2.96\,10^{-19}\). This is a component-level diagnostic. No conclusion about an integrated physical sign follows.
