# From one-loop norms to one real value

Derivation for the 16 December analysis, written on 17 December 2026 from the saved files. **Conditional result.** No physical value of \(F(1)\) has been enclosed here. The separate [angular review](../astra_audit_2026_12_17/REPORT.md) changes no input to this derivation.

## 1. Projected interference

Take vector QED, \(g=\mathrm{diag}(1,-1,-1,-1)\), \(\hbar=c=m_e=1\), \(s=q^2/m_e^2=x^2\). All spectral and Laplace variables below are dimensionless. Write \(F(s)=F_5^{\mathrm{1PI}}(s)\), with the overall \((\alpha/\pi)^5\) stripped, where \(\alpha\) is the fine-structure constant. Let \(J_{\ell,2j}\) be the coefficient of \(x^{2j}\) at loop order \(\ell\). Define \(y_i=(q-k_i)^2/q^2\) for outgoing photons \(k_i\). On the real triangle \(\mathcal T\) with \(y_i\ge0,\sum y_i=1\), set

\[
 \langle V,W\rangle=\frac1{4608}\int_{\mathcal T}
 \sum_\lambda\overline{V_\lambda}W_\lambda\,dy_1dy_2,\qquad
 M_j=\langle J_{1,2j},J_{1,2j}\rangle .
\]

Reflection across the photon plane fixes momenta. Each normal polarization contributes one minus sign. The even sector has dimension \([P(1)+P(-1)]/2=12\) for \(P(t)=(2+t)(1+t)^3\). With \(P_+\) the corresponding orthogonal projection, one-loop parity alone gives \(\langle J_1,J_2\rangle=\langle J_1,P_+J_2\rangle\). This concerns the summed, symmetry-preserving amplitudes.

Assume the [forest bounds](../o4_handoff_2026-12-11/forest_coefficients.py) \(A_{2j}/4^j,B_{2k}/4^k\) per unit polarization, including the \(5(2k)A_{2k}/8\) mass conversion in \(B_{2k}\). Area \(1/2\) gives \(\|P_+J_{2,2k}\|\le B_{2k}/(4^k\sqrt{768})\). For \(C_p=[s^p]F\), Cauchy–Schwarz then gives

\[
 |C_p|\le H_p=\sum_{j+k=p,\ j,k\ge2}
 \frac{\sqrt{M_j/192}\ B_{2k}}{4^k}.
\]

Thus the legacy convolution with denominator \(192\,4^p\) takes \(4^j\sqrt{192M_j}\) for the one-loop factor. Beyond \(j=60\), use \(A_{2j}/\sqrt2\) in that slot, which is conservative. Counting 12 rather than 24 improves the two-loop norm by \(\sqrt2\) for fixed \(M_j\). If both inputs are componentwise bounds the direct interference improves by two.

## 2. What can be used at a point

[null_frame.py](null_frame.py) forms the integer Gram polynomial with the virtual contraction \(-g\) after the transverse Ward check. The homogeneous monomial \(y_1^a y_2^b y_3^c\) integrates to \(a!b!c!/(a+b+c+2)!\). [diagonals.json](diagonals.json) stores the resulting \(M_j\) and the largest degree-\(2j\) Bernstein coefficient \(R_j\) of the unnormalized squared polarization sum. The nonnegative Bernstein basis sums to one, hence \(R_j\) bounds that sum everywhere. For a positive rule of mass \(1/2\), the corresponding replacement is \(4^j\sqrt{R_j/48}\). The integrated \(M_j\) cannot serve as a pointwise bound.

The [saved cross-check](crosschecks.json) reports 55 low-order pairs, maximum relative discrepancy \(5.78\times10^{-15}\) rounded up, and zero photon Ward residuals in the tested orders. These checks do not independently establish every higher norm or the two-loop Ward identities.

**Dalitz premise.** If the complete renormalized Taylor tensors are local homogeneous Lorentz polynomials of momentum degree \(2j\) and obey the coefficientwise Ward identities, the physical polarization sums reduce to metric contractions. The \(2p\) momenta pair into \(p\) scalar products, each linear in the Dalitz variables at fixed scale. The interference coefficient has degree at most \(p\). Bose symmetry applies to this contracted coefficient. Individual components in a moving frame need not be polynomial. These hypotheses must cover counterterms as well. The thesis discusses the \(p=8\) case in [part2_static_qed.tex](../../viole_laplace_thesis/part2_static_qed.tex), lines 893–900.

[simplex.py](simplex.py) charges the rounded degree-14 rule by the sum of absolute errors on its cardinal polynomials times a pointwise density bound. The latter is twice the mass-normalized uniform cap. At \(15\le p<224\), [one_loop.py](one_loop.py) charges both the integrated and discrete bounds. At \(p\ge224\) it charges both series tails. This controls the exact interference first. Truncation of the one-loop box and numerical error of the second loop enter separately.

## 3. A single moment match

Let \(b=7/4\), \(a=\alpha/\pi\), \(P_7(s)=\sum_{p=4}^7 C_ps^p\) and \(G(x)=[F(x^2)-P_7(x^2)]/x^{16}\), continuously extended by \(G(0)=C_8\). For the dimensionless Laplace parameter \(u\), define

\[
 d\nu_u=2x^{17}(2-x)e^{-ux}\,dx,\qquad
 \mu_j=\int_0^b x^{2j}\,d\nu_u .
\]

For one abscissa \(z\in(0,b]\) set \(w=\mu_1/z^2\). The signed low correction is enclosed by

\[
 -a^5\int_0^b G\,d\nu_u
 =-a^5\{\mu_0 C_8+w[G(z)-C_8]\}+\delta,\qquad
 |\delta|\le a^5\sum_{j\ge1}H_{8+j}|\mu_j-wz^{2j}|.
\]

The constant is integrated exactly and the \(j=1\) defect vanishes. To avoid subtracting nearly equal incomplete gamma functions, expand \(e^{-ux}=e^{-ub}\sum_{\ell\ge0}[u(b-x)]^\ell/\ell!\). For \(n=17+2j\), the beta integral yields

\[
 \mu_j=2e^{-ub}b^{n+1}\sum_{\ell\ge0}
 \frac{(ub)^\ell n!}{(n+\ell+1)!}
 \left(2-b+\frac{b(\ell+1)}{n+\ell+2}\right).
\]

The bracket is positive and at most two. From term \(L\) the factorial weight ratio is at most \(ub/(n+L+2)<1\) for the saved endpoints and \(L=156\). [majorants.py](majorants.py) bounds the rest geometrically. [certificate.py](certificate.py) uses \(p=9,\ldots,223\) explicitly, then bounds the two positive masses by \((\mu_0+|w|)/b^{16}\) times the forest series tail evaluated at \(b\), before the common \(a^5\) factor.

## 4. Decision rule

For \(z=1\), the [conditional certificate](certificate.json) uses the **entire input interval** \([-0.00015,0.00020]\). Under that assumption the absolute low corrections at \(u_-=20.62251671\) and \(u_+=20.64251671\) are below \(3.030\times10^{-26}\) and \(2.982\times10^{-26}\), respectively, against \(3.05\times10^{-26}\) each.

For the original [schedule](schedule.json), the estimated center must allow for a designed absolute radius \(E_F\) of approximately \(6.63732\times10^{-5}\). Require the **full outward enclosure** \([c-E_F,c+E_F]\subseteq[-0.00015,0.00020]\). Thus the center window is approximately \([-8.36268\times10^{-5},1.33627\times10^{-4}]\). Use the actual outward endpoints in a decision. This conservative window and N13's wider allowable window use different starting gates.

For a future verified interval, the read-only interval test uses the project's pinned Python environment with python-flint. The following example uses only hypothetical endpoints.

~~~powershell
python -B research/astra_audit_2026_12_16/certificate.py --test 1 -0.00015 0.00020
~~~

This checks sufficiency at both endpoints, not whether the input was obtained physically. A floating pilot cannot supply that input. The interval \(7/4<x<2\), threshold, upper tail and remaining sign-budget terms are outside this result.
