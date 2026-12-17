"""Audit source-strength scaling in the static QED profile, with m=1."""

import math
from fractions import Fraction

import mpmath as mp
from scipy.integrate import quad

from check_e3_static_qed import principal_value
from three_photon_amplitude import profile_moments


def wk_profile_scaled(radius: float, window: float) -> float:
    """Return R^6 times the magnitude of the WK profile divided by alpha^3."""
    scale = radius**6

    def weight(x: float) -> float:
        z = 2 * radius * x
        if z > 720:
            return 0.0
        integral = quad(
            lambda u: math.sqrt(1 - u * u) * math.exp(-z / u) / u,
            0, 1, epsabs=2e-14 / scale, epsrel=2e-9, limit=200,
        )[0]
        return scale * integral

    kernel = principal_value(weight, window, 5e-9)
    kernel -= math.pi**2 / 12 * weight(1)
    return 4 * kernel / math.pi


def verify_charge_projection() -> None:
    nodes = (1, 2, 4)
    weights = (Fraction(64, 45), Fraction(-4, 9), Fraction(1, 45))
    coefficients = [
        sum(weight * node**power for node, weight in zip(nodes, weights))
        for power in range(0, 8, 2)
    ]
    assert coefficients == [1, 0, 0, 64]
    print("Extrapolation coefficients in Z^0, Z^2, Z^4, Z^6:",
          *coefficients)


def main() -> None:
    verify_charge_projection()
    with mp.workdps(34):
        alpha = 1 / mp.mpf("137.035999084")
        c3 = mp.mpf(238) / 225 * (alpha / mp.pi)**4
        cw = 8 * alpha**3 / (45 * mp.pi)
        eta = mp.sqrt(c3 / cw)
        print(f"Leading double-scaling root: {mp.nstr(eta, 12)}")
        print("R, pair, three_photon, WK_per_Z2, "
              "WK_to_three_at_Z1, Z_for_10_percent, wk_to_leading")
        for radius in (12.0, 16.0, 20.63638512, 25.0, 40.0, 80.0):
            first = wk_profile_scaled(radius, 0.25)
            second = wk_profile_scaled(radius, 0.40)
            assert math.isclose(first, second, rel_tol=2e-7)
            wk = mp.mpf(second) * alpha**3 / radius**6
            pair, three = profile_moments(
                mp.mpf(radius), alpha, three_photon_loops=2,
            )
            ratio = wk / three
            charge = mp.sqrt(mp.mpf("0.1") / ratio)
            sample = (radius, pair, three, wk, ratio, charge,
                      wk / (cw / radius**6))
            print(", ".join(mp.nstr(value, 11) for value in sample))


if __name__ == "__main__":
    main()
