"""A uniform (Coulomb-branch) mass as the regulator, for the weight z^p (GATE_6_BOUNDS section 4).

With all four propagators of mass M and the weight built from the massive invariants, the four-dimensional
box with powers (1+p, 1-p, 1+p, 1-p) is a Mellin-Barnes integral over the dimensionally regulated one:

    I_M = (1/2 pi i) int Gamma(-w) (M^2)^w B(w) dw,     -2 < Re w < 0,

so closing to the right, with B(w) = P_{-2}/w^2 + P_{-1}/w + P_0 + ...,

    I_M = P_{-2} L^2/2 + (P_{-1} + gamma P_{-2}) L + (P_0 + gamma P_{-1} + (gamma^2/2 + pi^2/12) P_{-2}) + O(M^2 L^2),

with L = log M^2. The leading coefficient is half the double pole. At p = 0 this is the known one-loop result of
Alday, Henn, Plefka and Schuster, 2 log(M^2/-s) log(M^2/-t) - pi^2 (times 1/st).
"""
from __future__ import annotations

import numpy as np

EULER = 0.57721566490153286061
_PHI: dict = {}


def box_taylor(p, S: float, T: float, orders: int = 3, points: int = 24, radius: float = 0.1) -> list:
    """Taylor coefficients in eta of (-t)^eta N_eta(p; s/t) at Euclidean s = -S, t = -T, from the continued box
    (as in external/pysecdec/box_laurent.proved). c_0 = 4 sin(pi p)/(pi p); the Laurent coefficients of the box are
    P_{-2} = c_0/K, P_{-1} = -c_1/K, P_0 = c_2/K with K = s t (s/t)^p."""
    import mpmath as mp

    from . import lorentzian_edges as le

    with mp.workdps(25):
        p = mp.mpmathify(p)
        samples = [mp.exp(eta * mp.log(T)) * le.box_continued(p, eta, mp.mpf(S) / T, mp.mpf(0))
                   for eta in (radius * mp.expjpi(mp.mpf(2 * m) / points) for m in range(points))]
        return [complex(sum(f * mp.expjpi(-mp.mpf(2 * m * k) / points) for m, f in enumerate(samples))
                        / points / mp.mpf(radius) ** k) for k in range(orders)]


def _phi_coefficients(s, N: int = 40):
    """Chebyshev coefficients on [0, 1] of Phi_s(kappa) = int_0^oo v^(s-1) dv / (v^2 + 2 kappa v + 1)^2. Phi_s is
    analytic near [0, 1] (nearest singularity at kappa = -1), so 40 nodes give machine precision."""
    import mpmath as mp

    key = complex(s)
    if key in _PHI:
        return _PHI[key]
    k = np.cos(np.pi * (np.arange(N) + 0.5) / N)
    vals = []
    with mp.workdps(25):
        for kp in (k + 1) / 2:
            kp = mp.mpf(kp)
            f1 = mp.quad(lambda v: v ** (s - 1) / (v * v + 2 * kp * v + 1) ** 2, [0, 1])
            f2 = mp.quad(lambda x: x ** (3 - s) / (1 + 2 * kp * x + x * x) ** 2, [0, 1])
            vals.append(complex(f1 + f2))
    T = np.cos(np.outer(np.arange(N), np.arccos(k)))
    c = (2.0 / N) * (T @ np.array(vals))
    c[0] /= 2
    _PHI[key] = c
    return c


def inner_integral(a, b, m: float, p):
    """int_0^oo v^(1+2p) dv / ((a+m) v^2 + 2 m v + (b+m))^2 = A^(-s/2) C^(s/2-2) Phi_s(m/sqrt(AC)), s = 2 + 2p;
    stable also at the double root a = b = 0."""
    s = 2 + 2 * p
    A, C = a + m, b + m
    phi = np.polynomial.chebyshev.chebval(2 * (m / np.sqrt(A * C)) - 1, _phi_coefficients(s))
    return A ** (-s / 2) * C ** (s / 2 - 2) * phi


def massive_box(p, M2: float, S: float, T: float, n: int = 160) -> complex:
    """s t (s/t)^p I_M by direct quadrature: Feynman parameters alpha_1 = u x, alpha_3 = u (1-x), alpha_2 = (1-u) y,
    alpha_4 = (1-u)(1-y); the u-integral in closed form (inner_integral, with v = u/(1-u)); Gauss-Legendre panels in
    -log x and -log y, refined around the mass scales."""
    from scipy.special import gamma as G

    def nodes(c):
        cuts = sorted({np.log(2), max(np.log(2) + 1, c - 12), c - 3, c + 3, c + 12, c + 60})
        g, w = np.polynomial.legendre.leggauss(n)
        xs, ws = [], []
        for lo, hi in zip(cuts[:-1], cuts[1:]):
            if hi > lo:
                xs.append((hi - lo) / 2 * g + (hi + lo) / 2)
                ws.append((hi - lo) / 2 * w)
        return np.concatenate(xs), np.concatenate(ws)

    xi, wx = nodes(np.log(S / M2))
    ze, wy = nodes(np.log(T / M2))
    x, y = np.exp(-xi), np.exp(-ze)
    X, Y = x * (1 - x), y * (1 - y)
    fx = 2 * wx * x * X ** p
    fy = 2 * wy * y * Y ** (-p)
    total = (fx[:, None] * fy[None, :] * inner_integral(S * X[:, None], T * Y[None, :], M2, p)).sum()
    return complex(S * T * (S / T) ** p * total / (G(1 + p) ** 2 * G(1 - p) ** 2))


def leading_expansion(p, M2: float, S: float, T: float) -> complex:
    """S(L) = c0 L^2/2 + (gamma c0 - c1) L + (c2 - gamma c1 + (gamma^2/2 + pi^2/12) c0), the expansion predicted by
    the Mellin-Barnes integral in the mass, for s t (s/t)^p I_M."""
    c0, c1, c2 = box_taylor(p, S, T)
    L = np.log(M2)
    return complex(c0 * L * L / 2 + (EULER * c0 - c1) * L + (c2 - EULER * c1 + (EULER ** 2 / 2 + np.pi ** 2 / 12) * c0))


def regulator_exchange(p, M2: float, S: float = 1.0928077571488455, T: float = 2.9071922428511545,
                       n: int = 120) -> dict:
    """The direct massive box against the expansion; the remainder should be O(M^2 L^2)."""
    q, q2 = massive_box(p, M2, S, T, n), massive_box(p, M2, S, T, 2 * n)
    sl = leading_expansion(p, M2, S, T)
    L = np.log(M2)
    return {"Q": q2, "S": sl, "ratio": abs(q2 - sl) / (M2 * L * L), "converged": abs(q2 - q) < 1e-9 * abs(q2)}
