"""Cross-check the continuum witness and fourth cumulant in the E2c note."""

from fractions import Fraction
from itertools import product

import mpmath as mp


def check_continuum() -> None:
    """Compare independent heat-time and mass quadratures at M = c = Z = 1."""
    maximum_kernel_error = mp.mpf(0)
    maximum_profile_error = mp.mpf(0)
    for r in map(mp.mpf, ("0.25", "1", "4", "12")):
        closed_kernel = mp.exp(-r) * (1 + r) / (2 * mp.pi * r**3)
        heat_kernel = mp.quad(
            lambda t: mp.exp(-r**2 / (4 * t) - t)
            / ((4 * mp.pi * t) ** mp.mpf("1.5") * t),
            [0, 1, mp.inf],
        )
        mass_kernel = mp.quad(
            lambda u: u * mp.exp(-u * r) / (2 * mp.pi * r),
            [1, mp.inf],
        )
        closed_profile = 2 * mp.exp(-r) * (
            1 / r + 3 / r**2 + 6 / r**3 + 6 / r**4
        )
        mass_profile = 2 * mp.quad(
            lambda u: u**3 * mp.exp(-r * u), [1, mp.inf]
        )
        maximum_kernel_error = max(
            maximum_kernel_error,
            abs(heat_kernel / closed_kernel - 1),
            abs(mass_kernel / closed_kernel - 1),
        )
        maximum_profile_error = max(
            maximum_profile_error, abs(mass_profile / closed_profile - 1)
        )
    assert maximum_kernel_error < mp.mpf("1e-52")
    assert maximum_profile_error < mp.mpf("1e-52")
    print("Exterior kernel max relative error:",
          mp.nstr(maximum_kernel_error, 8))
    print("Reduced profile max relative error:",
          mp.nstr(maximum_profile_error, 8))

    maximum_momentum_error = mp.mpf(0)
    for z in map(mp.mpf, ("0.001", "0.9", "1.0000001", "10", "100")):
        once = mp.quad(lambda s: (1 - z) / ((s + z) * (s + 1)), [1, mp.inf])
        twice = mp.quad(
            lambda s: (z - 1) ** 2 / ((s + z) * (s + 1) ** 2), [1, mp.inf]
        )
        maximum_momentum_error = max(
            maximum_momentum_error,
            abs(once - mp.log(2 / (z + 1))),
            abs(twice - once - (z - 1) / 2),
        )
    assert maximum_momentum_error < mp.mpf("1e-52")
    print("Momentum subtraction max absolute error:",
          mp.nstr(maximum_momentum_error, 8))
    cutoffs = (10, 1000, 1000000)
    unsubtracted = [mp.log((cutoff + 1) / mp.mpf(2)) for cutoff in cutoffs]
    print("Unsubtracted continuum at z = 1:",
          [mp.nstr(value, 10) for value in unsubtracted])


def covariance(i: int, j: int) -> Fraction:
    """Use a positive definite AR(1) covariance on four distinct labels."""
    return Fraction(1, 2 ** abs(i - j))


def wick_moment(labels: tuple[int, ...]) -> Fraction:
    if not labels:
        return Fraction(1)
    if len(labels) % 2:
        return Fraction(0)
    first, *remaining = labels
    return sum(
        (
            covariance(first, partner)
            * wick_moment(tuple(remaining[:index] + remaining[index + 1 :]))
            for index, partner in enumerate(remaining)
        ),
        start=Fraction(0),
    )


def difference_of_products_moment(labels: tuple[int, ...]) -> Fraction:
    answer = Fraction(0)
    for choices in product((0, 1), repeat=len(labels)):
        positive = tuple(i for i, sign in zip(labels, choices) if sign == 0)
        negative = tuple(i for i, sign in zip(labels, choices) if sign == 1)
        signed_moment = (-1) ** len(negative) * wick_moment(negative) ** 2
        answer += wick_moment(positive) ** 2 * signed_moment
    return answer


def check_wick_cumulant() -> None:
    pairings = (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2)))
    disconnected = sum(
        difference_of_products_moment(left)
        * difference_of_products_moment(right)
        for left, right in pairings
    )
    connected = difference_of_products_moment((0, 1, 2, 3)) - disconnected
    first, second, third = (
        covariance(*left) * covariance(*right) for left, right in pairings
    )
    expected = 4 * (first * second + first * third + second * third)
    assert connected == expected == Fraction(9, 64)
    gaussian_connected = sum(
        (2 * covariance(*left) ** 2) * (2 * covariance(*right) ** 2)
        for left, right in pairings
    ) - disconnected
    assert gaussian_connected == 0
    print("Fourth connected moment, product field:", connected)
    print("Fourth connected moment, matching Gaussian:", gaussian_connected)


def check_static_cumulant() -> None:
    """Integrate four-cycle terms for m = 1 and z = (0, 1, 2, 4)."""
    coordinates = (0, 1, 2, 4)
    pairings = (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2)))
    total_frequency = mp.mpf(0)
    total_energy = mp.mpf(0)
    for first, second in product(pairings, repeat=2):
        if first == second:
            continue
        a1, a2 = (abs(coordinates[i] - coordinates[j]) for i, j in first)
        b1, b2 = (abs(coordinates[i] - coordinates[j]) for i, j in second)
        length = a1 + a2 + b1 + b2
        denominator = (4 * mp.pi) ** 4 * a1 * a2 * b1**3 * b2**3

        def spectrum(beta: mp.mpf) -> mp.mpf:
            return mp.exp(-length * beta) * (1 + b1 * beta) * (1 + b2 * beta)

        frequency = mp.quad(
            lambda omega: omega**4 * spectrum(mp.sqrt(1 + omega**2)),
            [0, 1, mp.inf],
        )
        energy = mp.quad(
            lambda b: b * (b**2 - 1) ** mp.mpf("1.5") * spectrum(b),
            [1, 2, mp.inf],
        )
        assert frequency > 0
        total_frequency += 2 * frequency / (mp.pi * denominator)
        total_energy += 2 * energy / (mp.pi * denominator)

    relative_error = abs(total_frequency / total_energy - 1)
    assert relative_error < mp.mpf("1e-52")
    print("Static fourth cumulant, four dipoles:",
          mp.nstr(total_frequency, 16))
    print("Frequency versus energy relative error:",
          mp.nstr(relative_error, 8))



def main() -> None:
    with mp.workdps(70):
        check_continuum()
        check_wick_cumulant()
        check_static_cumulant()


if __name__ == "__main__":
    main()
