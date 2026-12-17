"""Numerical two-loop gamma* -> 3 gamma amplitude at complex s (O4/O5 engine).

An evaluation of the renormalized two-loop amplitude J^(2)(xi), s = xi^2,
that imports nothing from the exact two-loop engine (prepare_two_loop_virtual,
integrate_two_loop_virtual, qed_graph_columns). Design: research/o4_engine_design.md.

Conventions (m = 1).
* Minkowski Dirac matrices, metric (+,-,-,-), S(k) = (kslash + 1)/(k^2 - 1).
* Loop momenta are Wick rotated, l = (i l4, l1, l2, l3) with (l1..l4) real; the
  measure is d^4l_E/pi^2. External momenta are xi*p_i with p_i real at s = 1.
* The propagator shifts are subset sums of the incoming photon momenta, with one
  common translation of the time component that centres them (Proposition of
  part2_static_qed.tex).
* J^(1) = sum over 6 orderings of int d^4l_E/pi^2 {Tr[e0 S e1 S e2 S e3 S](xi) - (xi = 0)}.
  This is three_photon_amplitude.box up to a constant CONST checked in the gates.
* J^(2) (a = alpha/pi stripped) = (1/4) sum over 60 orderings of
  int d^4l_E/pi^2 {Tr[outer chain with one inner function](xi) - (xi = 0)},
  with inner functions int d^4q_E/pi^2 gamma^mu (...) gamma_mu / q_M^2:
  Sigma_R (zero-momentum subtraction, delta = 1), Lambda_R (delta = 0) and G
  (no subtraction). The zero-momentum mass scheme is converted to the on-shell
  scheme by adding (5/8) xi dJ^(1)/dxi.

Everything here is floating point: results are NUMERICAL EVIDENCE.
"""
from __future__ import annotations

import itertools
import math

import numpy as np

ETA = np.array([1.0, -1.0, -1.0, -1.0])
_I2, _Z2 = np.eye(2), np.zeros((2, 2))
_SIG = (np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]),
        np.array([[1, 0], [0, -1]], complex))
G = np.array([np.block([[_I2, _Z2], [_Z2, -_I2]]).astype(complex)]
             + [np.block([[_Z2, s], [-s, _Z2]]) for s in _SIG])          # gamma^mu
GL = np.array([ETA[a] * G[a] for a in range(4)])                        # gamma_mu
ONE = np.eye(4, dtype=complex)
# vec(gamma^mu X gamma_mu) = KMAP vec(X) for row-major vec
KMAP = sum(np.kron(G[m], GL[m].T) for m in range(4))


def kmap(X):
    """gamma^mu X gamma_mu over the last two axes."""
    sh = X.shape
    return (X.reshape(sh[:-2] + (16,)) @ KMAP.T).reshape(sh)


def mdot(a, b):
    """Minkowski bilinear form (no complex conjugation) over the last axis."""
    return a[..., 0] * b[..., 0] - a[..., 1] * b[..., 1] - a[..., 2] * b[..., 2] - a[..., 3] * b[..., 3]


def slash(v):
    """v_mu gamma^mu for upper-index v of shape (..., 4)."""
    return np.einsum("...m,mij->...ij", np.asarray(v) * ETA, G)


def propagator(k):
    """S(k) = (kslash + 1)/(k^2 - 1) for complex momenta k (..., 4)."""
    return (slash(k) + ONE) / (mdot(k, k) - 1.0)[..., None, None]


# --- closed-form t-moments ------------------------------------------------------
# With z = B/A:  I_k = int_0^1 t^k/(1 - t z),  J_k = int_0^1 t^k/(1 - t z)^2,
# T = int_0^1 t log(1 - t z),  L0 = int_0^1 log(1 - t z).
_NSER = 13
_ZSMALL = 0.05     # 0.05^13 ~ 1e-17; above it the recursion loses about 1.3 digits per step


def _horner(z, coeffs):
    acc = np.full_like(z, coeffs[-1])
    for c in coeffs[-2::-1]:
        acc = acc * z + c
    return acc


def tmoments(A, B, kI=3, kJ=3):
    """Normalized moments for A - tB with Re(A - tB) > 0 on [0, 1].

    Returns dict with 'I' (list kI+1), 'J' (list kJ+1), 'T', 'L0' and 'logA'.
    Series for |z| < 0.2, closed forms (forward recursion) otherwise.
    """
    A = np.asarray(A, complex)
    B = np.asarray(B, complex)
    z = B / A
    small = np.abs(z) < _ZSMALL
    out_I = [np.empty_like(z) for _ in range(kI + 1)]
    out_J = [np.empty_like(z) for _ in range(kJ + 1)]
    T = np.empty_like(z)
    L0 = np.empty_like(z)
    if small.any():
        zs = z[small]
        n = np.arange(_NSER, dtype=float)
        for k in range(kI + 1):
            out_I[k][small] = _horner(zs, 1.0 / (n + k + 1))
        for k in range(kJ + 1):
            out_J[k][small] = _horner(zs, (n + 1) / (n + k + 1))
        nn = n + 1.0                                   # series in z^nn, nn >= 1
        T[small] = -zs * _horner(zs, 1.0 / (nn * (nn + 2)))
        L0[small] = -zs * _horner(zs, 1.0 / (nn * (nn + 1)))
    big = ~small
    if big.any():
        zb = z[big]
        # log(1 - z): principal branch is the continuous one, since 1 - tz = (A - tB)/A
        # with Re(A - tB) > 0 on [0, 1] (checked by the callers through minRe).
        Lg = np.log1p(-zb)
        Ik = -Lg / zb
        out_I[0][big] = Ik
        Is = [Ik]
        for k in range(1, max(kI, kJ) + 1):
            Ik = (Ik - 1.0 / k) / zb
            Is.append(Ik)
            if k <= kI:
                out_I[k][big] = Ik
        Jk = 1.0 / (1.0 - zb)
        out_J[0][big] = Jk
        for k in range(1, kJ + 1):
            Jk = (Jk - Is[k - 1]) / zb
            out_J[k][big] = Jk
        T[big] = (zb * zb - 1.0) * Lg / (2 * zb * zb) - 1.0 / (2 * zb) - 0.25
        L0[big] = -1.0 - (1.0 - zb) * Lg / zb
    return {"I": out_I, "J": out_J, "T": T, "L0": L0, "logA": np.log(A), "z": z}


# --- inner functions ---------------------------------------------------------------
def sigma_R(p):
    """Subtracted self-energy insertion int d^4q_E/pi^2 gamma^mu S(p+q) gamma_mu / q_M^2.

    Sigma_R(p) = 2 pslash I1(u) - 4 I0(u), u = -p^2, I_k = int y^k log(1 + y u).
    p: (..., 4) complex. Returns (..., 4, 4).
    """
    psq = mdot(p, p)
    mom = tmoments(np.ones_like(psq), psq, kI=0, kJ=0)   # A - tB = 1 - t p^2 = 1 + t u
    return 2.0 * slash(p) * mom["T"][..., None, None] - 4.0 * mom["L0"][..., None, None] * ONE


def gauss01(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return (x + 1) / 2, w / 2


def vertex_scalars(p1, p2, nu=16):
    """Scalar u-integrals of the subtracted vertex (see vertex_R)."""
    u, w = gauss01(nu)
    p1s, p2s, p12 = mdot(p1, p1)[..., None], mdot(p2, p2)[..., None], mdot(p1, p2)[..., None]
    A = 1.0 - u * p1s - (1 - u) * p2s
    B = -(u * u * p1s + 2 * u * (1 - u) * p12 + (1 - u) ** 2 * p2s)
    m = tmoments(A, B, kI=2, kJ=0)
    I0, I1, I2 = (m["I"][k] / A for k in range(3))
    L = 0.5 * m["logA"] + m["T"]
    sc = {
        "a0": (I0 * w).sum(-1), "a1u": (u * I1 * w).sum(-1), "a1v": ((1 - u) * I1 * w).sum(-1),
        "buu": (u * u * I2 * w).sum(-1), "bvv": ((1 - u) ** 2 * I2 * w).sum(-1),
        "buv": (u * (1 - u) * I2 * w).sum(-1), "L": (L * w).sum(-1),
        "minRe": np.minimum(A.real, (A - B).real).min(-1),
    }
    return sc


def vertex_R(p1, p2, eps, E=None, nu=16):
    """Lambda_R(p1, p2; e) = int d^4q_E/pi^2 gamma^mu S(p1+q) eslash S(p2+q) gamma_mu / q_M^2 - (p = 0).

    p1, p2: (N, 4); eps: (P, 4) polarization vectors (upper index); E their slashes.
    Returns (N, P, 4, 4).
    """
    if E is None:
        E = slash(eps)
    sc = vertex_scalars(p1, p2, nu)
    P1, P2 = slash(p1)[:, None], slash(p2)[:, None]          # (N,1,4,4)
    Ee = E[None]                                              # (1,P,4,4)
    c = lambda key: sc[key][:, None, None, None]
    a1 = sc["a1u"] + sc["a1v"]
    X = ((sc["a0"] - a1 + sc["buv"])[:, None, None, None] * (P2 @ Ee @ P1)
         + (-sc["a1u"] + sc["buu"])[:, None, None, None] * (P1 @ Ee @ P1)
         + (-sc["a1v"] + sc["bvv"])[:, None, None, None] * (P2 @ Ee @ P2)
         + c("buv") * (P1 @ Ee @ P2))
    pe1, pe2 = mdot(p1[:, None, :], eps[None]), mdot(p2[:, None, :], eps[None])   # (N,P)
    Y = (pe1 + pe2) * sc["a0"][:, None] - 2 * (sc["a1u"][:, None] * pe1 + sc["a1v"][:, None] * pe2)
    return 2 * X - 4 * Y[..., None, None] * ONE + 2 * (sc["a0"] - 1 - sc["L"])[:, None, None, None] * Ee


def triangle_rule(n):
    """Collapsed Gauss rule on u1, u2 >= 0, u1 + u2 <= 1 (area 1/2)."""
    t, wt = gauss01(n)
    a, b = np.meshgrid(t, t, indexing="ij")
    wa, wb = np.meshgrid(wt, wt, indexing="ij")
    u1, u2 = a.ravel(), ((1 - a) * b).ravel()
    return np.stack([u1, u2, 1 - u1 - u2], -1), (wa * wb * (1 - a)).ravel()


# monomials x^alpha, |alpha| <= 3, in three variables
_MONO = [a for d in range(4) for a in itertools.product(range(4), repeat=3) if sum(a) == d]
_MONO_INDEX = {a: i for i, a in enumerate(_MONO)}


def _poly_mul(p, q):
    out = {}
    for a, ca in p.items():
        for b, cb in q.items():
            key = tuple(x + y for x, y in zip(a, b))
            out[key] = out.get(key, 0) + ca * cb
    return out


def _coefficient_tensor():
    """T[j1, j2, j3, alpha]: C1_j1 C2_j2 C3_j3 = sum_alpha T x^alpha with C_k0 = 1, C_kj = delta_kj - x_j."""
    def C(k, j):
        if j == 0:
            return {(0, 0, 0): 1}
        e = [0, 0, 0]
        e[j - 1] = 1
        d = {tuple(e): -1}
        if k == j:
            d[(0, 0, 0)] = 1
        return d
    T = np.zeros((4, 4, 4, len(_MONO)))
    for j1, j2, j3 in itertools.product(range(4), repeat=3):
        poly = _poly_mul(_poly_mul(C(1, j1), C(2, j2)), C(3, j3))
        for a, c in poly.items():
            T[j1, j2, j3, _MONO_INDEX[a]] += c
    return T.reshape(64, len(_MONO))


_TCOEF = _coefficient_tensor()


def g_scalars(p1, p2, p3, ntri=10):
    """Monomial integrals M_alpha = int x^alpha/Delta^2 (|alpha| <= 3), M'_alpha = int x^alpha/Delta (|alpha| <= 1)."""
    U, w = triangle_rule(ntri)                                 # (Q,3), (Q,)
    ps = [p1, p2, p3]
    gram = np.stack([np.stack([mdot(ps[i], ps[j]) for j in range(3)], -1) for i in range(3)], -2)  # (N,3,3)
    A = 1.0 - np.einsum("qi,ni->nq", U, np.stack([gram[:, i, i] for i in range(3)], -1))
    B = -np.einsum("qi,qj,nij->nq", U, U, gram)
    m = tmoments(A, B, kI=2, kJ=3)
    A2 = A * A
    M = np.empty((A.shape[0], len(_MONO)), complex)
    for d in range(4):
        idx = [i for i, a in enumerate(_MONO) if sum(a) == d]
        basis = np.stack([w * np.prod(U ** np.array(_MONO[i]), -1) for i in idx], -1)   # (Q, n_d)
        M[:, idx] = (m["J"][d] / A2) @ basis
    Mp = np.empty((A.shape[0], 4), complex)
    Mp[:, 0] = (m["I"][1] / A) @ w
    Mp[:, 1:] = (m["I"][2] / A) @ (w[:, None] * U)
    minre = np.minimum(A.real, (A - B).real).min(-1)
    return M, Mp, minre


def g_function(p1, p2, p3, Ea, Eb, ntri=10, monitor=None):
    """G(p1,p2,p3; ea, eb) = int d^4q_E/pi^2 gamma^mu S(p1+q) ea S(p2+q) eb S(p3+q) gamma_mu / q_M^2.

    p_i: (N,4); Ea: (Pa,4,4); Eb: (Pb,4,4). Returns (N, Pa, Pb, 4, 4).
    monitor: optional list; the minimum of Re A, Re(A - B) over the nodes is appended.
    """
    M, Mp, minre = g_scalars(p1, p2, p3, ntri)
    if monitor is not None:
        monitor.append(float(minre.min()))
    N = M.shape[0]
    W = (M @ _TCOEF.T).reshape(N, 4, 4, 4)
    V = np.stack([np.broadcast_to(ONE, (N, 4, 4)), slash(p1), slash(p2), slash(p3)], 1)   # (N,4,4,4)
    # Y[j1,j2] = sum_j3 W[j1,j2,j3] V[j3]
    Y = np.einsum("nabc,ncij->nabij", W, V)
    VEb = V[:, :, None] @ Eb[None, None]                            # (N,4(j2),Pb,4,4)
    Z = np.einsum("nbqij,nabjk->nqaik", VEb, Y)                     # (N,Pb,4(j1),4,4)
    VEa = V[:, :, None] @ Ea[None, None]                            # (N,4(j1),Pa,4,4)
    X = np.einsum("napij,nqajk->npqik", VEa, Z)                     # (N,Pa,Pb,4,4)
    # A~_k = sum_j W'^(k)_j V_j with W'^(k)_0 = M'_0, W'^(k)_j = delta_kj M'_0 - M'_j
    At = []
    for k in range(1, 4):
        coef = np.empty((N, 4), complex)
        coef[:, 0] = Mp[:, 0]
        for j in range(1, 4):
            coef[:, j] = (k == j) * Mp[:, 0] - Mp[:, j]
        At.append(np.einsum("nj,njab->nab", coef, V))
    EaEb = Ea[:, None] @ Eb[None]                                   # (Pa,Pb,4,4)
    t12 = EaEb[None] @ At[2][:, None, None]
    t23 = At[0][:, None, None] @ EaEb[None]
    t13 = kmap(Ea[None, :, None] @ At[1][:, None, None] @ Eb[None, None])
    return kmap(X + t12 + t23 - 0.5 * t13)


# --- outer quadrature on R^4 -------------------------------------------------------
def sphere3_rule(npsi, ntheta, nphi):
    """Product rule on S^3 with weights summing to 1; symmetric under omega -> -omega.

    psi is measured from the Euclidean time axis (component 4): Chebyshev-U nodes in
    cos(psi) (weight sin^2 psi), Gauss-Legendre in cos(theta), trapezoid in phi.
    Returns omega (M, 4) ordered (x, y, z, t) and weights (M,).
    """
    k = np.arange(1, npsi + 1)
    cpsi = np.cos(k * np.pi / (npsi + 1))
    wpsi = np.pi / (npsi + 1) * np.sin(k * np.pi / (npsi + 1)) ** 2
    ct, wt = np.polynomial.legendre.leggauss(ntheta)
    phi = 2 * np.pi * (np.arange(nphi) + 0.5) / nphi
    C, T, P = np.meshgrid(cpsi, ct, phi, indexing="ij")
    W = np.meshgrid(wpsi, wt, np.full(nphi, 2 * np.pi / nphi), indexing="ij")
    spsi, st = np.sqrt(1 - C ** 2), np.sqrt(1 - T ** 2)
    om = np.stack([spsi * st * np.cos(P), spsi * st * np.sin(P), spsi * T, C], -1).reshape(-1, 4)
    w = (W[0] * W[1] * W[2]).ravel()
    return om, w / w.sum()


def radial_rule(nr, scale=1.0, split=None):
    """Nodes r and weights for int_0^inf 2 r^3 f(r) dr (the d^4l/pi^2 radial measure).

    r = scale * t/(1 - t), Gauss-Legendre in t. With split = (r0, n0), an extra
    Gauss-Legendre block on [0, r0] with n0 nodes and the map on [r0, inf).
    """
    if split is None:
        t, wt = gauss01(nr)
        r = scale * t / (1 - t)
        return r, 2 * r ** 3 * wt * scale / (1 - t) ** 2
    r0, n0 = split
    x, wx = gauss01(n0)
    ra, wa = r0 * x, r0 * wx
    t, wt = gauss01(nr)
    rb = r0 + scale * t / (1 - t)
    wb = wt * scale / (1 - t) ** 2
    r = np.concatenate([ra, rb])
    return r, 2 * r ** 3 * np.concatenate([wa, wb])


def outer_grid(nr, npsi, ntheta, nphi, scale=1.0, split=None):
    """Euclidean nodes (N, 4) as (x, y, z, t) and weights for int d^4l_E/pi^2."""
    r, wr = radial_rule(nr, scale, split)
    om, wo = sphere3_rule(npsi, ntheta, nphi)
    nodes = (r[:, None, None] * om[None]).reshape(-1, 4)
    return nodes, (wr[:, None] * wo[None]).ravel()


def outer_grid_mixed(r0, n_in, na_in, nr_out, na_out, scale=1.0):
    """Gauss-Legendre shells on [0, r0] with a fine S^3 rule (na_in) and the mapped rule on
    [r0, inf) with a coarse one (na_out). Same measure as outer_grid."""
    x, wx = gauss01(n_in)
    ra, wa = r0 * x, 2 * (r0 * x) ** 3 * r0 * wx
    t, wt = gauss01(nr_out)
    rb = r0 + scale * t / (1 - t)
    wb = 2 * rb ** 3 * wt * scale / (1 - t) ** 2
    out_n, out_w = [], []
    for r, wr, na in ((ra, wa, na_in), (rb, wb, na_out)):
        om, wo = sphere3_rule(na, na, 2 * na)
        out_n.append((r[:, None, None] * om[None]).reshape(-1, 4))
        out_w.append((wr[:, None] * wo[None]).ravel())
    return np.concatenate(out_n), np.concatenate(out_w)


def wick(nodes):
    """Euclidean (x, y, z, t) -> Minkowski (i t, x, y, z)."""
    return np.stack([1j * nodes[:, 3], nodes[:, 0], nodes[:, 1], nodes[:, 2]], -1).astype(complex)


# --- the amplitude --------------------------------------------------------------------
ORIENTATIONS = list(itertools.permutations((1, 2, 3)))


def _bit(leg):
    return 1 << (leg - 1)


class Config:
    """Four incoming momenta at s = 1 (real Minkowski, sum zero) and polarizations per leg."""

    def __init__(self, momenta, pols):
        self.p = np.asarray(momenta, float)
        assert np.allclose(self.p.sum(0), 0)
        self.pols = [np.atleast_2d(np.asarray(e, float)) for e in pols]
        self.npol = tuple(e.shape[0] for e in self.pols)
        self.E = [slash(e) for e in self.pols]
        K = np.array([sum((self.p[j] for j in (1, 2, 3) if m & _bit(j)), np.zeros(4)) for m in range(8)])
        c0 = -(K[:, 0].max() + K[:, 0].min()) / 2
        self.K = K + np.array([c0, 0, 0, 0])          # centred shifts, subset masks 0..7
        self.halfwidth = (K[:, 0].max() - K[:, 0].min()) / 2

    def layout(self, arr, legs):
        """(N, P_legs..., 4, 4) -> (N, d0, d1, d2, d3, 4, 4) with singleton axes."""
        legs = list(legs)
        order = sorted(range(len(legs)), key=lambda i: legs[i])
        if order != list(range(len(legs))):
            arr = np.moveaxis(arr, [1 + i for i in order], list(range(1, 1 + len(legs))))
        shape = [arr.shape[0]] + [self.npol[L] if L in legs else 1 for L in range(4)] + [4, 4]
        return arr.reshape(shape)

    def pol_factor(self, L):
        shape = [1] + [self.npol[i] if i == L else 1 for i in range(4)] + [4, 4]
        return self.E[L].reshape(shape)


def _product(factors):
    M = factors[0]
    for f in factors[1:]:
        M = M @ f
    return M


def _chain_trace(factors):
    """Tr of the product; the two halves are multiplied separately (fewer products when
    the polarization axes are split between them) and contracted in the trace."""
    h = (len(factors) + 1) // 2
    L, R = _product(factors[:h]), _product(factors[h:])
    return (L * np.swapaxes(R, -1, -2)).sum((-2, -1))


def _diagram_set(cfg, S, SSS, V, Gf, orient, loops=2, dS=None):
    """Traces (one loop, list of 10 two-loop diagrams) for one orientation, full pol layout.

    S[m], SSS[m]: propagators and S Sigma S per mask; V(L, mleft, mright); Gf(ma, mb, mc, La, Lb).
    dS[m] = xi dS[m]/dxi; if given, the one-loop entry is (trace, xi d(trace)/dxi).
    """
    L1, L2, L3 = orient
    m1, m2, m3, m4 = 7, _bit(L2) | _bit(L3), _bit(L3), 0
    E0, E1, E2, E3 = (cfg.pol_factor(L) for L in (0, L1, L2, L3))
    Sm = [S[m1], S[m2], S[m3], S[m4]]
    one = _chain_trace([E0, Sm[0], E1, Sm[1], E2, Sm[2], E3, Sm[3]])
    if dS is not None:
        der = 0
        for i, m in enumerate((m1, m2, m3, m4)):
            f = list(Sm)
            f[i] = dS[m]
            der = der + _chain_trace([E0, f[0], E1, f[1], E2, f[2], E3, f[3]])
        one = (one, der)
    if loops == 1:
        return one, []
    two = []
    for i, m in enumerate((m1, m2, m3, m4)):              # self-energy on propagator i
        f = list(Sm)
        f[i] = SSS[m]
        two.append(_chain_trace([E0, f[0], E1, f[1], E2, f[2], E3, f[3]]))
    two.append(_chain_trace([E0, Sm[0] @ V(L1, m1, m2) @ Sm[1], E2, Sm[2], E3, Sm[3]]))
    two.append(_chain_trace([E0, Sm[0], E1, Sm[1] @ V(L2, m2, m3) @ Sm[2], E3, Sm[3]]))
    two.append(_chain_trace([E0, Sm[0], E1, Sm[1], E2, Sm[2] @ V(L3, m3, m4) @ Sm[3]]))
    two.append(_chain_trace([Sm[3] @ V(0, m4, m1) @ Sm[0], E1, Sm[1], E2, Sm[2], E3]))
    two.append(_chain_trace([E0, Sm[0] @ Gf(m1, m2, m3, L1, L2) @ Sm[2], E3, Sm[3]]))
    two.append(_chain_trace([E0, Sm[0], E1, Sm[1] @ Gf(m2, m3, m4, L2, L3) @ Sm[3]]))
    return one, two


def _chunk_values(cfg, lM, xi, nu, ntri, zero, loops=2):
    """Sum over orientations of the one- and two-loop traces at the nodes lM (N, 4).

    Returns (one (N, P0..P3), two_by_class dict, min over the nodes of the real parts
    that must stay positive: Re(1 - k^2), and Re A, Re(A - B) of every inner function).
    zero=True evaluates every propagator at l (the overall subtraction term).
    """
    N = lM.shape[0]
    masks = range(8)
    k = {m: lM if zero else lM + xi * cfg.K[m] for m in masks}
    S, SSS, dS = {}, {}, {}
    minre = [np.inf]
    for m in masks:
        if zero and m > 0:
            S[m] = S[0]
            if loops == 2:
                SSS[m] = SSS[0]
            continue
        s = propagator(k[m])
        # Re(1 - k^2) > 0: propagator denominator and the self-energy log branch
        minre[0] = min(minre[0], float((1.0 - mdot(k[m], k[m])).real.min()))
        S[m] = s.reshape(N, 1, 1, 1, 1, 4, 4)
        if not zero:      # xi d/dxi S(l + xi K) = -S (xi Kslash) S
            dS[m] = (-(s @ slash(xi * cfg.K[m]) @ s)).reshape(N, 1, 1, 1, 1, 4, 4)
        if loops == 2:
            SSS[m] = (s @ sigma_R(k[m]) @ s).reshape(N, 1, 1, 1, 1, 4, 4)
    vcache, gcache = {}, {}

    def V(L, ml, mr):
        key = (L, 0, 0) if zero else (L, ml, mr)
        if key not in vcache:
            minre[0] = min(minre[0], vertex_scalars(k[ml], k[mr], nu)["minRe"].min())
            vcache[key] = cfg.layout(vertex_R(k[ml], k[mr], cfg.pols[L], cfg.E[L], nu), [L])
        return vcache[key]

    def Gf(ma, mb, mc, La, Lb):
        key = (0, 0, 0, La, Lb) if zero else (ma, mb, mc, La, Lb)
        if key not in gcache:
            mon = []
            g = g_function(k[ma], k[mb], k[mc], cfg.E[La], cfg.E[Lb], ntri, monitor=mon)
            minre[0] = min(minre[0], mon[0])
            gcache[key] = cfg.layout(g, [La, Lb])
        return gcache[key]

    one_tot, der_tot = 0, 0
    by_class = {"se": 0, "vertex": 0, "g": 0}
    for orient in ORIENTATIONS:
        one, two = _diagram_set(cfg, S, SSS, V, Gf, orient, loops, None if zero else dS)
        if not zero:
            one, der = one
            der_tot = der_tot + der
        one_tot = one_tot + one
        if loops == 1:
            continue
        by_class["se"] = by_class["se"] + sum(two[:4])
        by_class["vertex"] = by_class["vertex"] + sum(two[4:8])
        by_class["g"] = by_class["g"] + sum(two[8:])
    if not zero:
        by_class["xi_d_one"] = der_tot
    return one_tot, by_class, minre[0]


CLASSES = ("se", "vertex", "g")


def integrate(cfg, xis, nodes, weights, nu=16, ntri=10, chunk=2048, loops=2):
    """int d^4l_E/pi^2 of the summed traces at each xi, minus the xi = 0 term.

    Returns dict: 'one' (nxi, P0..P3); 'xi_d_one' = xi dJ^(1)/dxi (nxi, P0..P3);
    'classes' {se, vertex, g} (nxi, P0..P3) with the factor 1/4 included, zero-momentum
    mass scheme (zero if loops == 1); 'minRe'. The on-shell two-loop amplitude is
    sum(classes) + (5/8) xi_d_one.
    """
    if cfg.npol[0] * cfg.npol[1] * cfg.npol[2] * cfg.npol[3] > 4:
        chunk = min(chunk, 1024)
    xis = list(xis)
    shape = (len(xis),) + cfg.npol
    one = np.zeros(shape, complex)
    der = np.zeros(shape, complex)
    classes = {c: np.zeros(shape, complex) for c in CLASSES}
    zero_one = np.zeros(cfg.npol, complex)
    zero_cls = {c: np.zeros(cfg.npol, complex) for c in CLASSES}
    minre = np.inf
    for start in range(0, nodes.shape[0], chunk):
        lM = wick(nodes[start:start + chunk])
        w = weights[start:start + chunk]
        o, bc, _ = _chunk_values(cfg, lM, 0.0, nu, ntri, zero=True, loops=loops)
        zero_one += np.tensordot(w, o, 1)
        if loops == 2:
            for c in CLASSES:
                zero_cls[c] += np.tensordot(w, bc[c], 1)
        for i, xi in enumerate(xis):
            o, bc, mr = _chunk_values(cfg, lM, xi, nu, ntri, zero=False, loops=loops)
            minre = min(minre, mr)
            one[i] += np.tensordot(w, o, 1)
            der[i] += np.tensordot(w, bc["xi_d_one"], 1)
            if loops == 2:
                for c in CLASSES:
                    classes[c][i] += np.tensordot(w, bc[c], 1)
    one -= zero_one
    for c in CLASSES:
        classes[c] = 0.25 * (classes[c] - zero_cls[c])
    return {"one": one, "xi_d_one": der, "classes": classes, "minRe": minre}


def _worker(args):
    momenta, pols, xis, nodes, weights, nu, ntri, loops = args
    return integrate(Config(momenta, pols), xis, nodes, weights, nu, ntri, loops=loops)


def integrate_parallel(cfg, xis, nodes, weights, nu=16, ntri=10, nproc=12, pieces=None, pool=None,
                       loops=2):
    """integrate() with the outer nodes split over worker processes (results are additive)."""
    import multiprocessing as mp_
    pieces = pieces or 4 * nproc
    tasks = [(cfg.p, cfg.pols, list(xis), nodes[i::pieces], weights[i::pieces], nu, ntri, loops)
             for i in range(pieces)]
    if pool is None:
        with mp_.get_context("spawn").Pool(nproc) as p:
            parts = p.map(_worker, tasks, chunksize=1)
    else:
        parts = pool.map(_worker, tasks, chunksize=1)
    out = {"one": sum(r["one"] for r in parts), "xi_d_one": sum(r["xi_d_one"] for r in parts),
           "classes": {c: sum(r["classes"][c] for r in parts) for c in CLASSES},
           "minRe": min(r["minRe"] for r in parts)}
    return out
