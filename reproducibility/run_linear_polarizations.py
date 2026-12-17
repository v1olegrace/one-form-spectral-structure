"""Local one- and two-loop four-photon Taylor coefficients for linear polarizations.

Each leg is polarized either normal to the scattering plane (N) or in the plane
and transverse to its momentum (P). The amplitude is multilinear in the
polarizations, so P vectors are taken as integer vectors and the result is
divided by their norms. Values are exact rationals, normalized as in
integrate_two_loop_virtual.finite_amplitudes: the invariants are those of the
integer momenta (right angle: s=4, t=u=-2).

Usage:
    python run_linear_polarizations.py --point oblique --degree 10 --out results.jsonl
    python run_linear_polarizations.py --point oblique --degree 10 --config NNNN --memory

Results are appended as JSON lines with the fractions as strings, so a fit
never forces a rerun.
"""

import argparse
import contextlib
import io
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction
from itertools import product
from math import gcd, isqrt

POINTS = {
    # name: (momenta, (s, t, u)); axis 0 is the Wick-rotated energy axis.
    "right-angle": (((1, 1, 0, 0), (1, -1, 0, 0), (-1, 0, -1, 0), (-1, 0, 1, 0)), (4, -2, -2)),
    "oblique": (((5, 5, 0, 0), (5, -5, 0, 0), (-5, -3, -4, 0), (-5, 3, 4, 0)), (100, -20, -80)),
    "pythagorean": (((13, 13, 0, 0), (13, -13, 0, 0), (-13, -5, -12, 0), (-13, 5, 12, 0)),
                    (676, -208, -468)),
}
SIGNS = (-1, 1, 1, 1)
NORMAL = (0, 0, 0, 1)
EVEN = ["".join(c) for c in product("NP", repeat=4) if c.count("N") % 2 == 0]
ODD_CHECK = "NPPP"


def in_plane(momentum):
    """Integer vector (0, -p_y, p_x, 0)/g and its Euclidean norm."""
    _, px, py, _ = momentum
    g = gcd(px, py)
    v = (0, -py // g, px // g, 0)
    norm2 = v[1] ** 2 + v[2] ** 2
    root = isqrt(norm2)
    assert root * root == norm2, "in-plane vector norm must be an integer"
    return v, root


def check_point(momenta, invariants):
    s, t, u = invariants
    assert s + t + u == 0
    for p in momenta:
        assert p[0] ** 2 == p[1] ** 2 + p[2] ** 2 + p[3] ** 2, "massless"
    def inv(a, b):
        q = [x + y for x, y in zip(momenta[a], momenta[b])]
        return q[0] ** 2 - q[1] ** 2 - q[2] ** 2 - q[3] ** 2
    assert (inv(0, 1), inv(0, 2), inv(0, 3)) == (s, t, u), (inv(0, 1), inv(0, 2), inv(0, 3))


def compute(point, config, degree):
    from integrate_two_loop_virtual import calculate

    momenta, invariants = POINTS[point]
    check_point(momenta, invariants)
    polarizations, scale = [], Fraction(1)
    for leg, kind in zip(momenta, config):
        if kind == "N":
            polarizations.append(NORMAL)
        else:
            vector, norm = in_plane(leg)
            assert sum(a * b for a, b in zip(vector[1:], leg[1:])) == 0
            polarizations.append(vector)
            scale *= norm
    start = time.time()
    with contextlib.redirect_stdout(io.StringIO()):
        one, renormalized = calculate(momenta, tuple(polarizations), SIGNS, degree)
    assert all(v == 0 for k, v in renormalized.items() if k < 2), renormalized
    one = Fraction(one) / scale
    two = Fraction(renormalized.get(2, 0), 4) / scale
    return {"point": point, "invariants": invariants, "config": config, "degree": degree,
            "one_loop": str(one), "two_loop": str(two), "seconds": round(time.time() - start, 1)}


def peak_memory_mb():
    """Peak resident memory of this process in MiB."""
    if sys.platform == "win32":
        import ctypes
        from ctypes import wintypes

        class Counters(ctypes.Structure):
            _fields_ = [("cb", wintypes.DWORD), ("PageFaultCount", wintypes.DWORD),
                        ("PeakWorkingSetSize", ctypes.c_size_t), ("WorkingSetSize", ctypes.c_size_t),
                        ("QuotaPeakPagedPoolUsage", ctypes.c_size_t), ("QuotaPagedPoolUsage", ctypes.c_size_t),
                        ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
                        ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
                        ("PagefileUsage", ctypes.c_size_t), ("PeakPagefileUsage", ctypes.c_size_t)]
        counters = Counters()
        counters.cb = ctypes.sizeof(Counters)
        kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
        kernel32.GetCurrentProcess.restype = wintypes.HANDLE
        kernel32.K32GetProcessMemoryInfo.argtypes = [wintypes.HANDLE, ctypes.POINTER(Counters), wintypes.DWORD]
        kernel32.K32GetProcessMemoryInfo.restype = wintypes.BOOL
        if not kernel32.K32GetProcessMemoryInfo(kernel32.GetCurrentProcess(), ctypes.byref(counters), counters.cb):
            raise OSError(ctypes.get_last_error())
        return counters.PeakWorkingSetSize / 2**20
    import resource

    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--point", choices=sorted(POINTS), required=True)
    parser.add_argument("--degree", type=int, nargs="+", required=True)
    parser.add_argument("--config", nargs="+", default=EVEN + [ODD_CHECK])
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--out")
    parser.add_argument("--memory", action="store_true", help="report peak RAM of a single serial run")
    options = parser.parse_args()
    jobs = [(options.point, c, d) for d in options.degree for c in options.config]
    if options.memory or options.workers == 1:
        results = []
        for job in jobs:
            row = compute(*job)
            row["peak_mb"] = round(peak_memory_mb())
            results.append(row)
            print(json.dumps(row), flush=True)
    else:
        results = []
        with ProcessPoolExecutor(max_workers=options.workers) as pool:
            futures = [pool.submit(compute, *job) for job in jobs]
            for future in as_completed(futures):
                row = future.result()
                results.append(row)
                print(json.dumps(row), flush=True)
    if options.out:
        with open(options.out, "a", encoding="utf-8") as handle:
            for row in results:
                handle.write(json.dumps(row) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
