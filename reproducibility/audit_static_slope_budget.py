"""Local audit of the WK contribution to the static QED slope diagnostic."""

import argparse
import math

import mpmath as mp
from scipy.integrate import quad
from scipy.optimize import brentq

from audit_static_source_scaling import wk_profile_scaled
from check_e3_static_qed import principal_value
from three_photon_amplitude import profile_moments

ROOT = "20.63638512"


def wk_laplace_moment(radius: float, order: int, window: float) -> float:
    """Return the signed moment of the published WK Laplace kernel."""
    scale = radius ** (order + 4)

    def weight(x: float) -> float:
        damping = 2 * radius * x
        if damping > 720:
            return 0.0
        integrated = quad(
            lambda v: v ** (1 - order) * math.sqrt(1 - v * v)
            * math.exp(-damping / v),
            0, 1, epsabs=2e-14 / scale, epsrel=2e-9, limit=200,
        )[0]
        return scale * x ** (order - 2) * integrated

    kernel = principal_value(weight, window, 5e-9)
    kernel -= math.pi**2 / 12 * weight(1)
    return kernel / scale


def solve_shifted_root(
    alpha: mp.mpf, source: mp.mpf, nominal: mp.mpf
) -> float:
    """Solve the truncated model with the cubic source term included."""
    prefactor = 8 * alpha**3 / mp.pi

    def diagnostic(radius: float) -> float:
        p0, t0 = profile_moments(
            radius, alpha, 0, three_photon_loops=2,
        )
        p1, t1 = profile_moments(
            radius, alpha, 1, three_photon_loops=2,
        )
        i2 = wk_laplace_moment(radius, 2, 0.25)
        i3 = wk_laplace_moment(radius, 3, 0.25)
        return float(p1 + t1 - 2 * (p0 + t0)
                     + source**2 * prefactor * (i2 - i3))

    return brentq(diagnostic, float(nominal) - 1e-4,
                  float(nominal) + 0.4, xtol=1e-9)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solve", action="store_true",
                        help="also solve the shifted truncated-model root")
    options = parser.parse_args()
    with mp.workdps(34):
        alpha = 1 / mp.mpf("137.035999084")
        root = mp.mpf(ROOT)
        radius = float(root)
        prefactor = alpha**3 / mp.pi
        moments = []
        for n in (2, 3):
            a = wk_laplace_moment(radius, n, 0.25)
            b = wk_laplace_moment(radius, n, 0.40)
            assert math.isclose(a, b, rel_tol=2e-7)
            moments.append(mp.mpf(b))
        i2, i3 = moments
        signed_wk_phi = -4 * prefactor * i2
        wk_reference = wk_profile_scaled(radius, 0.40) * alpha**3 / root**6
        assert abs(-signed_wk_phi / wk_reference - 1) < mp.mpf("1e-8")
        wk_d = 8 * prefactor * (i2 - i3)

        args = {"three_photon_loops": 2}
        pair0, photon0 = profile_moments(root, alpha, 0, **args)
        pair1, photon1 = profile_moments(root, alpha, 1, **args)
        pair2, photon2 = profile_moments(root, alpha, 2, **args)
        d_three = photon1 - 2 * photon0
        d_linear = pair1 + photon1 - 2 * (pair0 + photon0)
        d_derivative = 2 * (pair1 + photon1) - pair2 - photon2
        h = mp.mpf("0.1")
        later = sum(profile_moments(root + h, alpha, 0, **args))
        finite_difference = (pair0 + photon0 - mp.exp(2 * h) * later) / h
        charge_phi = mp.sqrt(mp.mpf("0.1") * photon0 / abs(signed_wk_phi))
        charge_d = mp.sqrt(mp.mpf("0.1") * abs(d_three / wk_d))
        charge_delta_u = mp.sqrt(mp.mpf("0.01") * abs(d_derivative / wk_d))
        delta_u = -charge_phi**2 * wk_d / d_derivative

        results = {
            "radius_mr": root,
            "phi_WK_per_Z2": signed_wk_phi,
            "d_WK_per_Z2": wk_d,
            "d_3gamma": d_three,
            "d_linear_at_nominal_root": d_linear,
            "d_linear_derivative": d_derivative,
            "B_h_over_h_at_root_for_h_0p1": finite_difference,
            "charge_for_10_percent_phi": charge_phi,
            "charge_for_10_percent_d_3gamma": charge_d,
            "charge_for_linearized_delta_u_0p01": charge_delta_u,
            "linearized_delta_u_at_charge_phi": delta_u,
        }
        for label, value in results.items():
            print(label, mp.nstr(value, 12))
        if options.solve:
            shifted = solve_shifted_root(alpha, charge_phi, root)
            print("truncated_model_root_with_WK", f"{shifted:.10f}")
            print("truncated_model_shift_in_mr", f"{shifted-float(root):.10f}")



if __name__ == "__main__":
    main()
