"""Reproduce the static one-loop light-by-light checks in the E3 note."""

import argparse
import math
from collections.abc import Callable
from functools import lru_cache

import sympy as sp
from scipy.integrate import quad
from scipy.special import spence


@lru_cache(maxsize=1)
def small_x_series() -> dict[int, sp.Rational]:
    """Taylor series of the Blomqvist spectral numerator below threshold."""
    x = sp.Symbol("x")
    stop = 20
    powers = range(1, 12)
    log_cut = -sum(x ** (2 * n) / n for n in powers)
    log_ratio = 2 * sum(x ** (2 * n + 1) / (2 * n + 1)
                        for n in range(11))
    dilog = sum(x ** (2 * n) / n**2 for n in powers)
    geom = sum(x ** (2 * n) for n in range(11))
    terms = (
        -2 * x * dilog,
        -x * log_cut**2,
        (1 - x**2) * log_cut * log_ratio / x**2,
        (1 - x**2) * log_ratio**2 / (4 * x),
        (2 - x**2) * geom * log_cut / x,
        (3 - 2 * x**2) * geom * log_ratio,
        -3 * x,
    )
    series = sp.expand(sum(terms))
    return {n: series.coeff(x, n) for n in range(1, stop, 2)}


def numerator(x: float) -> float:
    """Blomqvist's two real branches, away from x=1."""
    if x < 0.08:
        return sum(float(value) * x**n
                   for n, value in small_x_series().items())
    x2 = x * x
    if x < 1:
        log_cut = math.log1p(-x2)
        log_ratio = math.log1p(x) - math.log1p(-x)
        return (
            -2 * x * spence(1 - x2)
            - x * log_cut**2
            + (1 - x2) / x2 * log_cut * log_ratio
            + (1 - x2) / (4 * x) * log_ratio**2
            + ((2 - x2) / x * log_cut + (3 - 2 * x2) * log_ratio)
            / (1 - x2)
            - 3 * x
        )
    inv = 1 / x
    log_cut = math.log1p(-inv**2)
    log_ratio = math.log1p(inv) - math.log1p(-inv)
    log_x = math.log(x)
    weight = (3 * x2 + 1) / (2 * x)
    return (
        inv**2 * spence(1 - inv**2)
        - weight * (spence(1 - inv) - spence(1 + inv))
        - (2 * x2 - 1) / (2 * x2) * (log_cut**2 + log_ratio**2)
        - (2 * x - 1) * log_cut * log_ratio
        + weight / 2 * log_ratio**2
        - 2 * log_x * log_cut
        - weight * log_x * log_ratio
        + 5 * log_cut
        + (3 * x2 + 2) / x * log_ratio
        - (3 * x2 - 2) / (x2 - 1) * (x * log_cut + log_ratio)
        + 3 * log_x
        - 3
    )


def principal_value(
    weight: Callable[[float], float], window: float, tolerance: float
) -> float:
    """Subtract the common simple pole on a symmetric window."""
    residue = math.log(2) * weight(1)

    def raw(x: float) -> float:
        return weight(x) * numerator(x)

    def regular(x: float) -> float:
        return raw(x) - residue / (1 - x)

    lower = 1 - window
    upper = 1 + window
    return sum(
        quad(func, a, b, epsabs=tolerance, epsrel=1e-8, limit=250)[0]
        for func, a, b in (
            (raw, 0, lower),
            (regular, lower, 1),
            (regular, 1, upper),
            (raw, upper, math.inf),
        )
    )


def asymptotic_coefficient(power: int) -> sp.Expr:
    """Coefficient of R^-power in pi*V13 / (m*alpha*(Z*alpha)^3)."""
    return sp.simplify(sp.expand_func(
        small_x_series()[power] * sp.beta(
            sp.Rational(power + 1, 2), sp.Rational(3, 2)
        ) * sp.factorial(power - 2) / 2**power
    ))


def scaled_wk(radius: float, window: float, tolerance: float) -> float:
    """Return pi*R^5*V13/(m*alpha*(Z*alpha)^3) for R=mr."""
    def weight(x: float) -> float:
        z = 2 * radius * x
        if z > 720:
            return 0.0
        kernel = quad(
            lambda u: u * math.sqrt(1 - u * u) * math.exp(-z / u),
            0, 1, epsabs=2e-15, epsrel=5e-10, limit=150,
        )[0]
        return radius**4 * kernel / x**2

    return principal_value(weight, window, tolerance) - (
        math.pi**2 / 12 * weight(1)
    )


def momentum_wk(momentum: float) -> float:
    """Return m^2*V13(p)/(alpha*(Z*alpha)^3), with momentum=|p|/m."""
    if momentum == 0:
        return (2 / 15) * (
            principal_value(lambda x: x**-4, 0.25, 2e-10)
            - math.pi**2 / 12
        )

    def weight(x: float) -> float:
        kernel = quad(
            lambda u: (
                u**3 * math.sqrt(1 - u * u)
                / (momentum**2 * u**2 + 4 * x**2)
            ),
            0, 1, epsabs=1e-13, epsrel=1e-10,
        )[0]
        return 4 * kernel / x**2

    return principal_value(weight, 0.25, 2e-10) - (
        math.pi**2 / 12 * weight(1)
    )



def delbruck_coefficient() -> sp.Rational:
    """Soft electric coefficient in the convention of the 2:2 potential."""
    f1_born = sp.Rational(7, 1152)
    f2_born = -sp.Rational(73, 2304)
    return -(f1_born + f2_born)


def scaled_delbruck_fit(radius: float) -> float:
    """Return -R^4*V22/(m*alpha^2*(Z*alpha)^2) from the published fit."""
    numerator = 7.236 + 0.3099 * radius + 2.561 * radius**2
    denominator = (
        262.5 + 902.0 * radius + 751.7 * radius**2
        + 458.6 * radius**3 + 2.62 * radius**4 + 100 * radius**5
    )
    return radius**3 * numerator / denominator


def check_massless_bubble(momentum: float) -> float:
    """Independent angular integral for the static Coulomb projection."""
    def radial(q: float) -> float:
        if q < momentum:
            log_ratio = math.log1p(2 * q / (momentum - q))
        else:
            log_ratio = math.log1p(2 * momentum / (q - momentum))
        return log_ratio / (4 * math.pi**2 * q * momentum)

    return sum(quad(radial, a, b, epsabs=1e-12, epsrel=1e-10)[0]
               for a, b in ((0, momentum), (momentum, math.inf)))


def check_probe_smearing(radius: float, width: float) -> float:
    """Average R^-5 over a spherical probe, by double quadrature."""
    def radial(s: float) -> float:
        angular = quad(
            lambda u: (radius**2 + s**2 - 2 * radius * s * u) ** -2.5,
            -1, 1, epsabs=1e-13, epsrel=1e-11,
        )[0] / 2
        return 3 * s**2 * angular / width**3

    return quad(radial, 0, width, epsabs=1e-13, epsrel=1e-11)[0]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--radii", type=float, nargs="+",
                        default=[1, 2, 5, 10, 20, 40])
    args = parser.parse_args()
    if any(not 0.5 <= r <= 80 for r in args.radii):
        parser.error("the checked integration regime is 0.5 <= mr <= 80")

    series = small_x_series()
    assert series[1] == series[3] == 0
    leading = asymptotic_coefficient(5)
    following = asymptotic_coefficient(7)
    assert leading == sp.Rational(2, 225)
    print("Wichmann--Kroll rational coefficients:", leading, following)
    print("mr, pi*(mr)^5*V13/[m*alpha*(Z*alpha)^3], PV-window difference")
    for radius in args.radii:
        first = scaled_wk(radius, 0.25, 8e-11)
        second = scaled_wk(radius, 0.40, 4e-11)
        difference = abs(first - second)
        assert difference < 2e-7, (radius, first, second)
        print(f"{radius:g}, {second:.12g}, {difference:.3g}")

    print(f"Dimensionless zero-momentum moment: {momentum_wk(0):.12g}")
    # Volkov et al., arXiv:2509.03284v2, V13 supplemental benchmarks.
    reference = (
        (0.001, 0.05666592, 1.927567e-5),
        (0.5, 0.05179877, 2.090170e-5),
        (1.0, 0.04284435, 1.598265e-5),
        (2.0, 0.02665561, 8.829822e-6),
    )
    print("|p|/m, normalized momentum potential, reference deviations")
    for momentum, expected, uncertainty in reference:
        actual = momentum_wk(momentum)
        deviations = abs(actual - expected) / uncertainty
        assert deviations < 3, (momentum, actual, deviations)
        print(f"{momentum:g}, {actual:.12g}, {deviations:.3g} sigma")

    coefficient = delbruck_coefficient()
    assert coefficient == sp.Rational(59, 2304)
    print("Delbrueck 2:2 attractive coefficient:", coefficient)
    print("mr, normalized Delbrueck 2:2 Pade fit (published)")
    for radius in args.radii:
        print(f"{radius:g}, {scaled_delbruck_fit(radius):.10g}")
    assert math.isclose(
        scaled_delbruck_fit(1e5), float(coefficient), rel_tol=2e-4
    )
    for momentum in (0.2, 1.0, 3.0):
        actual = check_massless_bubble(momentum)
        assert math.isclose(actual, 1 / (8 * momentum), rel_tol=2e-10)
    for width in (0.1, 0.5, 1.0):
        radius = 2.0
        actual = check_probe_smearing(radius, width)
        result = 1 / (radius * (radius**2 - width**2)**2)
        assert math.isclose(actual, result, rel_tol=2e-10)
    print("Momentum projection and finite-probe checks passed.")


if __name__ == "__main__":
    main()
