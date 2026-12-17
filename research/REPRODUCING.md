# Reproducing the static QED analysis

**Viole LaPlace** · [Thesis 0.17](../viole_laplace_thesis/main.pdf) · [Part II source](../viole_laplace_thesis/part2_static_qed.tex)

The shorter paper is draft 0.5.8. Its positive spectral representation (H3) is conditional. Part II of the thesis studies a distinct question about the sign of a static QED observable. Throughout Part II, units are set by the electron pole mass, with $\hbar=c=1$, $x=\sqrt{q^2}/m_e$ and $s=x^2$.

## Rebuild the checks

Use CPython 3.13 in an isolated environment, from the checkout root. The certified requirements include the core dependencies and python-flint 0.9.0. The first command installs packages. One focused helicity test downloads the [versioned arXiv source](https://arxiv.org/src/2312.16966v2) on first use and verifies its SHA-256 before reading formulas. For offline replay, provide that archive as research/astra_audit_2026_12_12/reading/21_source.tar.gz in advance. None of the commands launches the long density integration.

~~~sh
python -m pip install -c constraints.txt -r reproducibility/requirements-certified.txt
python -m pytest -q -rs tests
python -m pytest -q research/astra_audit_2026_12_14/test_audit.py research/astra_audit_2026_12_15/test_round.py research/astra_audit_2026_12_15/P1validation/test_validation.py research/astra_audit_2026_12_16/test_norms.py
python research/astra_audit_2026_12_17/orbit_plan.py
python research/astra_audit_2026_12_17/inner_review.py
python research/astra_audit_2026_12_16/certificate.py --test 1 -0.00015 0.00020
~~~

The last command accepts a **hypothetical interval**. It checks sufficiency for the low-energy part of the error budget. A successful exit says nothing about whether the actual density lies in that interval. The two offline design checkers read saved JSON inputs and report counts and conditional bounds. They never evaluate the physical density.

The full suite includes a TeX build check where a toolchain is available. Two comparisons require third-party inputs kept out of the repository. The [budget script](../reproducibility/e4_budget_window.py) and [width audit](../reproducibility/audit_mpr_table.py) specify the sources and hashes. Follow the external-data instructions at the end of Part II. Check the skip summary before interpreting a test count. Never substitute a stored result for a missing measurement.

## Evidence map

| Question | Source | Control |
|---|---|---|
| What fixes the two endpoints? | [Window calculation](../reproducibility/e4_budget_window.py) | [Saved window](../output/data/e4_budget_window.json) and [regression tests](../tests/test_e4_audits.py) |
| How is the eighth coefficient obtained? | [Rational decomposition](o4_handoff_2026-12-11/exact_c8_parts.py), [projection](o4_handoff_2026-12-11/contracted_projection.py) | [Ward tests](o4_handoff_2026-12-11/ward_degree12.py) and [independent numerical engine](../reproducibility/o4_two_loop_numeric.py) |
| How are the absolute coefficients bounded? | [Forest bounds](o4_handoff_2026-12-11/forest_coefficients.py) and [complex outer contour](astra_audit_2026_12_15/R_d/derivation.md) | [Four-point rule](o4_handoff_2026-12-11/four_points.py) and [radial tail](astra_audit_2026_12_15/P0b/conclusion.md) |
| How does the single-value bound work? | [Exact one-loop norms](astra_audit_2026_12_16/diagonals.py) and [conditional proof](astra_audit_2026_12_16/REPORT.md) | [Cross-products](astra_audit_2026_12_16/crosschecks.json) and [moment checks](astra_audit_2026_12_16/test_norms.py) |
| How are symmetries and errors handled? | [Angular reductions](astra_audit_2026_12_17/REPORT.md), [ball arithmetic](astra_audit_2026_12_15/P1validation/REPORT.md) | [Driver validation](../output/astra_work/N14-OPUS-20261217T0535-bfb1/REPORT.md) |

The dated directory names retain the paths used in the calculations. Some files use tool labels to distinguish computational checks. The float and ball engines share conventions and gamma matrices. Replaying a script on the same inputs checks repeatability. It does not provide a second proof. Earlier estimates are retained as controls where the calculation depends on them. Read the current evidence tables on pages 51 and 52 of the thesis for their status.

## Inner denominator

For real outer momentum $P$ with radius $r$, set $\lambda=x/2$, $0<x<2$. Continue one inner parameter onto the ellipse with foci 0 and 1 and semiminor axis $d$. Put $z=\sqrt{1+4d^2}$ and $\tau=1-t$ for $t$ in the unit interval. For $\lambda z<1$, the centered three-photon masks give

$$
\operatorname{Re}D\ \ge\ (1-\lambda z)
 \left[1+\tau r^2+(1-\tau)\lambda z+\tau\lambda^2\right].
$$

The vertex joining masks 0 and 7 reaches zero at the positivity threshold. The estimate need not be saturated in the interior. Complex outer nodes and simultaneous continuation of two inner coordinates require separate arguments. The [smaller inner orders](astra_audit_2026_12_17/inner_orders.json) are a proposed design. Their work counts are not measured speedups.

## What remains open

The value $F_5^{\mathrm{1PI}}(1)\simeq2.698\times10^{-5}$ is a numerical pilot. The physical sign still depends on the absolute coefficient bounds, control of the radial and inner errors, transversality of the complete two-loop sum, and the antipodal identity before inner quadrature. The range $7/4<x<2$, the threshold, the higher-energy tail and the other contributions to the sign budget require separate control. The low-energy allocation alone cannot settle the endpoint signs.

## Build the reading copy

Use XeLaTeX, BibTeX, the fonts and packages declared in [main.tex](../viole_laplace_thesis/main.tex), including TeX Gyre Termes, SimSun and the newtx mathematics fonts. The final script requires PyMuPDF and fontTools. The published copy was built on Windows. Font availability and PDF timestamps can affect the bytes.

~~~sh
cd viole_laplace_thesis
xelatex -halt-on-error main
bibtex main
xelatex -halt-on-error main
xelatex -halt-on-error main
python map_math_text.py
~~~

The Unicode map step compares rendered pages and links before writing the accessible copy. Keep the original layout and inspect both pages of Table 5.
