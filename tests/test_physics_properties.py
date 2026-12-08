"""Property-based tests of the invariants the numerical code must respect.

The other test modules check the manuscript's claims on a fixed battery of
spectral models. This module lets Hypothesis choose the measures, masses and
radii, and checks properties that hold for *every* admissible input:

* soundness of the moment gate: the moments of a positive measure on
  [0, inf) are never declared incompatible, whatever the atoms;
* completeness on the two textbook violations: a_0 a_2 < a_1^2 (Cauchy-Schwarz,
  G2) and mass below zero with nonnegative moments (the localizer, G3);
* Gamma(r) = a_1/a_0 is a mean of the support, so it lies between the lowest
  and highest atom, and it is non-increasing in r (Gamma' = -variance);
* dimensional analysis: the continua of one Dirac fermion and one complex
  scalar depend on the mass only through x/m, so
  Phi(r; m) = m^2 Phi(m r; 1) and Gamma(r; m) = m Gamma(m r; 1);
* an analytic limit: for dnu/dx = C (x-e)^{p-1} e^{-d (x-e)},
  Gamma(r) = e + p/(r + d) exactly;
* the observed order of the edge law r (Gamma - 2m) -> p, which is 1.

Nothing here is a new physical claim; each property follows from the
definitions in ``reproducibility/spectral_models.py`` and
``reproducibility/moment_conditions.py``. The checks are numerical, at a
stated working precision, and are not interval certificates.

Hypothesis is derandomized, so a run is reproducible: the same examples are
drawn on every machine, and no example database is written.
"""

from __future__ import annotations

import sys
from pathlib import Path

import mpmath as mp
import pytest
from hypothesis import HealthCheck, assume, given, settings
from hypothesis import strategies as st

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "reproducibility"))
from moment_conditions import mass_from_log_ratio, moment_gate  # noqa: E402
from spectral_models import (  # noqa: E402
    Model,
    dirac_density,
    power_density,
    scalar_density,
)

# M_star is passed as an mpf, not a float: Model removes e^{r M_star} before
# quadrature and restores nothing, so a float-rounded M_star would leave a
# spurious factor e^{r (edge - M_star)} ~ 1 + 1e-16 r in Phi_scaled.
#
# Working precision of this module. It is set locally with mp.workdps in every
# test, never globally: other modules set mp.mp.dps at import time, and a
# global change here would make the suite depend on collection order.
DPS = 30

REPRODUCIBLE = settings(
    derandomize=True,
    database=None,
    deadline=None,
    max_examples=100,
    suppress_health_check=[HealthCheck.too_slow],
)
QUADRATURE = settings(REPRODUCIBLE, max_examples=25)


def _decimal(lo: str, hi: str) -> st.SearchStrategy:
    """Finite decimals in [lo, hi], turned into mpf at the working precision."""
    return st.decimals(
        min_value=lo, max_value=hi, places=6, allow_nan=False, allow_infinity=False
    ).map(str)


atoms = st.lists(
    st.tuples(_decimal("0.001", "10"), _decimal("0", "10")), min_size=1, max_size=4
)


def _moments(measure, count):
    return [
        mp.fsum(mp.mpf(w) * mp.mpf(x) ** n for w, x in measure) for n in range(count)
    ]


def _atomic_model(measure):
    lowest = min(mp.mpf(x) for _, x in measure)
    return Model(
        name="hypothesis",
        description="random positive atomic measure",
        atoms=list(measure),
        M_star=lowest,
    )


# --------------------------------------------------------------------------
# Moment gate: soundness and completeness
# --------------------------------------------------------------------------


@REPRODUCIBLE
@given(measure=atoms, n_max=st.integers(min_value=0, max_value=7))
def test_gate_never_refutes_a_positive_measure(measure, n_max):
    """A positive measure on [0, inf) may be refused, never declared incompatible.

    Refusal (UNRESOLVED_RANK_OR_PRECISION) is allowed: with fewer atoms than
    the Hankel order the matrix is singular. A G1/G2/G3 *violation* would be a
    false refutation of positivity.
    """
    with mp.workdps(DPS):
        ok, reason, diag = moment_gate(_moments(measure, n_max + 1))
        assert diag["status"] != "CHECKED_INCOMPATIBLE", reason
        assert ok == (diag["status"] == "CHECKED_COMPATIBLE")


@REPRODUCIBLE
@given(
    a0=_decimal("0.1", "10"),
    a1=_decimal("0.1", "10"),
    deficit=_decimal("0.000001", "0.99"),
)
def test_gate_detects_a_cauchy_schwarz_violation(a0, a1, deficit):
    """a_0 a_2 >= a_1^2 for every positive measure; below it, G2 must fire."""
    with mp.workdps(DPS):
        a0, a1 = mp.mpf(a0), mp.mpf(a1)
        a2 = a1**2 / a0 * (1 - mp.mpf(deficit))
        ok, reason, diag = moment_gate([a0, a1, a2])
        assert not ok
        assert reason.startswith("G2 violated"), reason
        assert diag["status"] == "CHECKED_INCOMPATIBLE"


@REPRODUCIBLE
@given(
    w1=_decimal("0.1", "10"),
    x1=_decimal("-5", "-0.1"),
    x2=_decimal("0.1", "5"),
    excess=_decimal("0.01", "10"),
)
def test_gate_detects_mass_below_zero(w1, x1, x2, excess):
    """Mass at x < 0 with every moment still nonnegative: only G3 can see it.

    The second weight is chosen so that a_1 and a_3 stay nonnegative; G1 and
    G2 then pass, and the localizer H_1 is indefinite.
    """
    with mp.workdps(DPS):
        w1, x1, x2 = mp.mpf(w1), mp.mpf(x1), mp.mpf(x2)
        w2 = w1 * max(1, (abs(x1) / x2) ** 3) * (1 + mp.mpf(excess))
        moments = [w1 * x1**n + w2 * x2**n for n in range(4)]
        assert all(a >= 0 for a in moments)
        ok, reason, _ = moment_gate(moments)
        assert not ok
        assert reason.startswith("G3 violated"), reason


@REPRODUCIBLE
@given(
    measure=atoms, n=st.integers(min_value=0, max_value=4), value=_decimal("-10", "0")
)
def test_gate_rejects_a_nonpositive_moment(measure, n, value):
    """G1: a_0 > 0 and a_n >= 0; a_0 = 0 is also rejected."""
    with mp.workdps(DPS):
        moments = _moments(measure, 5)
        moments[n] = mp.mpf(value)
        assume(n == 0 or moments[n] < 0)
        ok, reason, _ = moment_gate(moments)
        assert not ok
        assert reason.startswith("G1 violated"), reason


# --------------------------------------------------------------------------
# Sampled pencil: the log-ratio mass
# --------------------------------------------------------------------------


@REPRODUCIBLE
@given(mass=_decimal("0", "50"), h=_decimal("0.01", "2"))
def test_mass_from_log_ratio_inverts_the_exponential(mass, h):
    with mp.workdps(DPS):
        mass, h = mp.mpf(mass), mp.mpf(h)
        recovered = mass_from_log_ratio(mp.e ** (-h * mass), h)
        assert abs(recovered - mass) <= mp.mpf(10) ** (5 - DPS) * (1 + mass)


@REPRODUCIBLE
@given(
    ratio=st.one_of(_decimal("-5", "0"), _decimal("1.000001", "5")),
    h=_decimal("0.01", "2"),
)
def test_mass_from_log_ratio_refuses_ratios_outside_the_unit_interval(ratio, h):
    """A pencil eigenvalue of a positive measure lies in (0, 1]; outside, no bound."""
    with mp.workdps(DPS), pytest.raises(ValueError, match="No bound"):
        mass_from_log_ratio(mp.mpf(ratio), h)


# --------------------------------------------------------------------------
# Gamma(r): a mean of the support, non-increasing in r
# --------------------------------------------------------------------------


@REPRODUCIBLE
@given(measure=atoms, r1=_decimal("0", "20"), dr=_decimal("0.001", "20"))
def test_gamma_is_a_mean_of_the_support_and_non_increasing(measure, r1, dr):
    """Gamma = a_1/a_0 averages x under e^{-rx} dnu; dGamma/dr = -Var <= 0."""
    with mp.workdps(DPS):
        model = _atomic_model(measure)
        lo = min(mp.mpf(x) for _, x in measure)
        hi = max(mp.mpf(x) for _, x in measure)
        tol = mp.mpf(10) ** (4 - DPS) * (1 + hi)
        r1 = mp.mpf(r1)
        r2 = r1 + mp.mpf(dr)
        g1, g2 = model.Gamma(r1), model.Gamma(r2)
        assert lo - tol <= g2 <= g1 + tol <= hi + 2 * tol
        # log-convexity of Phi: a_0 a_2 >= a_1^2 at every r
        a0, a1, a2 = model.moments(r1, 3)
        assert a0 * a2 - a1**2 >= -tol * a0 * a2


# --------------------------------------------------------------------------
# Dimensional analysis: the mass is the only scale of one species
# --------------------------------------------------------------------------


@QUADRATURE
@given(
    species=st.sampled_from([dirac_density, scalar_density]),
    m=_decimal("0.2", "5"),
    r=_decimal("0.05", "10"),
)
def test_one_species_continuum_scales_with_its_mass(species, m, r):
    """Phi(r; m) = m^2 Phi(m r; 1) and Gamma(r; m) = m Gamma(m r; 1).

    rho_J(s) depends on m only through 4m^2/s and dnu = g^2 2x rho dx, so
    x = m y gives dnu = m^2 g^2 2y rho(y) dy. The e^{r M_*} factor that
    Model removes cancels on both sides, because M_* = 2m scales the same way.
    """
    with mp.workdps(DPS):
        m, r = mp.mpf(m), mp.mpf(r)
        scaled = Model(
            name="m", description="", M_star=2 * m, branches=[(2 * m, species(m), None)]
        )
        unit = Model(
            name="1", description="", M_star=2.0, branches=[(2, species(1), None)]
        )
        tol = mp.mpf(10) ** (8 - DPS)
        phi_m, phi_1 = scaled.Phi_scaled(r), unit.Phi_scaled(m * r)
        assert abs(phi_m / (m**2 * phi_1) - 1) < tol
        assert abs(scaled.Gamma(r) / (m * unit.Gamma(m * r)) - 1) < tol


# --------------------------------------------------------------------------
# Analytic limit and observed order
# --------------------------------------------------------------------------


@QUADRATURE
@given(
    edge=_decimal("0", "5"),
    p=_decimal("1", "4"),
    decay=_decimal("0.1", "3"),
    r=_decimal("0.05", "50"),
)
def test_gamma_of_a_gamma_distribution_is_exact(edge, p, decay, r):
    """For dnu/dx = C (x-e)^{p-1} e^{-d(x-e)}, Gamma(r) = e + p/(r + d).

    p >= 1, a density bounded at the edge, as in every model of the zoo
    (p = 1, 3/2, 5/2). For p < 1 power_density evaluates (x - e)^{p-1} from
    x - e, which cancels near a nonzero edge; at 30 digits the result then
    carries only about 20 (edge 1/32, p = 1/2, r = 0.05: relative error
    2.3e-20). That is a precision limit of the helper, not of the identity.
    """
    with mp.workdps(DPS):
        edge, p, decay, r = (mp.mpf(v) for v in (edge, p, decay, r))
        model = Model(
            name="gamma",
            description="",
            M_star=edge,
            branches=[(edge, power_density(edge, 1, p, decay), float(p))],
        )
        exact = edge + p / (r + decay)
        assert abs(model.Gamma(r) - exact) < mp.mpf(10) ** (10 - DPS) * exact


@pytest.mark.parametrize(
    "species,p", [(dirac_density, mp.mpf(3) / 2), (scalar_density, mp.mpf(5) / 2)]
)
def test_edge_law_converges_at_first_order(species, p):
    """r (Gamma - 2m) = p + O(1/r): halving 1/r halves the error.

    The observed order log2(e(r)/e(2r)) must approach 1 from below as r grows.
    The fixed-r edge exponents are checked in test_measure_and_hierarchy.py;
    this test checks the rate.
    """
    with mp.workdps(DPS):
        model = Model(
            name="edge",
            description="",
            M_star=2.0,
            branches=[(2, species(1), float(p))],
        )
        radii = [mp.mpf(50) * 2**k for k in range(5)]
        err = [abs(r * (model.Gamma(r) - 2) - p) for r in radii]
        orders = [mp.log(err[k] / err[k + 1], 2) for k in range(len(err) - 1)]
        assert all(mp.mpf("0.9") < q < mp.mpf("1.0") for q in orders), orders
        assert all(a < b for a, b in zip(orders, orders[1:], strict=False)), orders
