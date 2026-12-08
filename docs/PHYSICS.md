# Physics: conventions, hypotheses and where each result lives

This page is an index. It derives nothing new, and it does not restate the status of any claim. **The status of every claim is in the [Claim ledger](../README.md#claim-ledger)**, which a test parses, and in the [Status section](../README.md#status-be-precise-about-what-is-what) of the README. The canonical statements are in [`paper/paper.tex`](../paper/paper.tex), and its section names are cited below.

## Conventions

- **Units.** Natural units, ħ = c = 1. In the benchmarks the fermion mass is m = 1. Lengths are then in units of 1/m and masses in units of m. The dimensionless radius is u = mr, and the dimensions are [Φ] = m² and [D] = m³.
- **Breaking profile.** δ(r) = −(r/q∞) dq/dr. The sign makes δ ≥ 0 for screening. The reduced profile is Φ(r) = δ(r)/r² (paper, Definition "Breaking profile", eq. `eq:delta`). The paper explains the sign difference from Basile–Golmohammadi.
- **Laplace variables.** Φ(r) = ∫ e^{−rx} dν(x), with M\* = inf supp ν = √s\* (Theorem A, under the hypotheses below).
  - Moments: aₙ(r) = ∫ xⁿ e^{−rx} dν(x).
  - Effective mass: Γ(r) = −∂ᵣ log Φ = a₁/a₀ = ⟨x⟩ᵣ ≥ M\*.
- **Edge law.** If dν/dx ~ C(x − M\*)^{p−1} at the edge, then Γ(r) = M\* + p/r + O(r⁻²). One Dirac fermion has p = 3/2 and one complex scalar has p = 5/2 (section "Threshold bounds").

## Hypotheses (paper, section "Hypotheses")

| Label | Content, in short |
|---|---|
| `hyp:qft` | Unitary, Poincaré-invariant QFT in 3+1 dimensions, stable vacuum, rotational symmetry for the point source. Unitarity alone does **not** give H3. |
| `hyp:gap` | Coulomb pole of residue g_R² > 0; the rest of the spectral support lies in [s\*, ∞), s\* > 0. |
| `hyp:stieltjes`, **H3** | 𝒢(Q²) = g_R²/Q² + ∫_{s\*}^∞ dσ(s)/(Q² + s), with dσ ≥ 0 and ∫ dσ/(μ₀² + s) < ∞. **The central unproved input.** |
| `hyp:growth` | ∫ sᵏ e^{−r√s} dσ(s) < ∞ for every r > 0 and integer k ≥ 0. |
| `hyp:probe` | Non-dynamical, infinitely heavy source; linear response φ̃(p) = q_W 𝒢(Q²). This excludes the strong-source (Wichmann–Kroll) corrections. |

H3 is proved only in restricted settings:

- **Bubble chain:** it reduces to the sign of Z₃ (Appendix A).
- **Linear probe:** it is conditional on a positive Euclidean spectral representation of ⟨FF⟩ that obeys the Bianchi identity (`paper/appendix.tex`, `prop:transport`; [`notes/E2c_transport_linear_probe.md`](../notes/E2c_transport_linear_probe.md)).

The README's opening paragraph and Status section state exactly what remains open.

## Where each piece is derived and checked

| Topic | Derivation | Code | Tests |
|---|---|---|---|
| Laplace representation, Γ, Hankel pencils | `paper/paper.tex`: `thm:A` (Laplace representation), `thm:C` (logarithmic slope), `thm:E` (local hierarchy) | `reproducibility/laplace_geometry.py`, `falsification_suite.py`, `spectral_models.py` | `test_measure_and_hierarchy.py`, `test_physics_properties.py` |
| Finite moment conditions (the gate) | `paper/paper.tex`, section "Scope and failure modes" | `reproducibility/moment_conditions.py` | `test_bound_guards.py`, `test_physics_properties.py` |
| RPA kernel and the spacelike obstruction | [`notes/H3_RPA_proof_note_2026-09-29.md`](../notes/H3_RPA_proof_note_2026-09-29.md) | `reproducibility/rpa_kernel_conditions.py` | `test_rpa_*`, `test_h3_*` |
| Transport ⟨FF⟩ → static kernel (E2c) | [`notes/E2c_transport_linear_probe.md`](../notes/E2c_transport_linear_probe.md) | `reproducibility/transport_linear_probe.py` | `test_e2c_transport.py` |
| Nonlinear probe, Euler–Heisenberg (E3) | [`notes/E3_nonlinear_probe_EH.md`](../notes/E3_nonlinear_probe_EH.md) | `reproducibility/nonlinear_probe_eh.py` | `test_e3_nonlinear_probe.py` |
| Three-photon window (E4) | [`notes/E4_three_photon_window.md`](../notes/E4_three_photon_window.md) | `reproducibility/three_photon_*.py` | `test_three_photon_*.py` |
| Validated one-loop data | paper, numerics section | `reproducibility/one_loop_certified.py`, `verify_one_loop_output.py` | `test_one_loop_*.py`, CI job `certified` |

## What "checked" and "certified" mean here

The vocabulary is enforced by module boundary (README, Status):

- **`CHECKED`:** high-precision numerics without a rigorous error bound, for example mpmath quadrature at 30–50 digits.
- **`CERTIFIED`:** an interval enclosure (Arb through python-flint) or a proved inequality.
- **`PENDING_VERIFICATION`:** never guessed.

## Invariants the test suite enforces

These hold for every input the tests draw, not only for the model battery.

- **Positivity, soundness of the gate.** The finite-moment gate never declares a positive measure on [0, ∞) incompatible.
- **Positivity, completeness of the gate.** It detects a Cauchy–Schwarz deficit (G2), mass below zero (G3) and a nonpositive moment (G1).
- **Monotonicity.** Γ(r) lies between the lowest and highest point of the support and does not increase with r, because Γ′ = −Var ≤ 0. Φ is log-convex.
- **Dimensional analysis.** For one species, Φ(r; m) = m²Φ(mr; 1) and Γ(r; m) = mΓ(mr; 1).
- **Analytic limits.** Γ = e + p/(r + d) holds exactly for a gamma-distribution density. The Dirac edge law follows the two-term asymptotic expansion Γ = 2m + 3/(2r) − 5/(16mr²) + O(r⁻³).
- **Observed convergence order.** r(Γ − 2m) → p at order 1.
- **Gauge invariance.** Ward identities hold in the three-photon amplitude (E4 tests).

## Known numerical limits

- **Edge exponent p < 1.** `spectral_models.power_density` evaluates (x − e)^{p−1} from x − e. Near a nonzero edge, about 20 of 30 working digits survive. No model uses p < 1.
- **Platform round-off.** Four output files depend on the platform at round-off level. CI compares them scientifically (`scripts/compare_numerical_outputs.py`) rather than byte for byte.

## Reproduce

```bash
pip install -r requirements.txt -c constraints.txt
python make.py numerics    # every numerical result, byte-compared in CI
python make.py test
python make.py certified   # needs reproducibility/requirements-certified.txt
```
