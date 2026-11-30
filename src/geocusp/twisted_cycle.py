"""The Lorentzian chain of the cusp-local model as a regularised twisted cycle.

docs/GATE_6_GLOBAL.md, section 7. In the cusp-local model of CUSP_LOCAL_MODEL
section 8 (s = -1, the far propagator frozen),

    w = x02^2 = -alpha beta - rho,   u1 = x01^2 = w - beta,   u3 = x03^2 = w + alpha,
    z = -w/(u1 u3),   Omega_eta = rho^eta f(log z) d alpha d rho d beta / (w u1 u3).

1. Resolution. The polynomial map

       Psi(beta, y, x) = (alpha, beta, rho) = (y (x + beta - beta x), beta, beta (1-beta)(1-x) y)

   gives w = -beta y, u1 = -beta (1+y), u3 = (1-beta) x y, z = -1/((1-beta)(1+y) x), and

       Psi^* Omega_eta = - beta^(eta-1) (1-beta)^eta  y^(eta-1) (1+y)^(-1)  (1-x)^eta f(L) d beta d y d x / x.

   The divisors beta = 0 and y = 0 are the exceptional divisors over the two null lines
   through the cusp; they meet over the cusp itself.

2. The Lorentzian integral is the integral of Psi^* Omega_eta over the real chain
   Q = (0,1) x (0,oo) x loop, the loop being the unit circle of x from 1 clockwise to 1
   (CUSP_LOCAL_MODEL, "Lorentzian derivation").

3. Regularisation. For h holomorphic on |beta| <= R,

       int_0^R beta^(eta-1) h d beta = (e^(2 pi i eta) - 1)^(-1) oint_{|beta|=R} beta^(eta-1) h d beta,

   the circle starting at beta = R with the power continued. Applied in beta and in y,

       T_eta[F] = P/(e^(2 pi i eta)-1)^2 + (E_beta + E_y)/(e^(2 pi i eta)-1) + G,

   P the integral over the torus |beta| = |y| = R times the loop, E_beta and E_y with one
   circle and one real segment, G with none. P, E and G are analytic in eta at 0, and
   P at eta = 0 is (2 pi i)^3 M[F], the period of the weighted-divisor form over the
   capped cycle.

Everything above is the model. `full_near_end` checks that the same identity holds for the
full integrand next to the cusp after the transverse angle is integrated (Proposition T').
The contour of GATE_6_CONTOUR and the far end of an edge piece are not treated.
"""
from __future__ import annotations

from math import pi

import numpy as np


def resolution_identities() -> dict:
    """The identities of step 1, checked in exact arithmetic with sympy. All values True."""
    import sympy as sp

    beta, y, x, eta = sp.symbols("beta y x eta")
    alpha = y * (x + beta - beta * x)
    rho = beta * (1 - beta) * (1 - x) * y
    w = -alpha * beta - rho
    u1, u3 = w - beta, w + alpha
    jacobian = sp.Matrix([[sp.diff(alpha, y), sp.diff(alpha, x)], [sp.diff(rho, y), sp.diff(rho, x)]]).det()
    zero = lambda e: sp.simplify(e) == 0
    return {"w = -beta y": zero(w + beta * y),
            "u1 = -beta (1 + y)": zero(u1 + beta * (1 + y)),
            "u3 = (1 - beta) x y": zero(u3 - (1 - beta) * x * y),
            "z = -1/((1 - beta)(1 + y) x)": zero(-w / (u1 * u3) + 1 / ((1 - beta) * (1 + y) * x)),
            "jacobian = -beta (1 - beta) y": zero(jacobian + beta * (1 - beta) * y),
            "d(alpha, rho, beta)/d(beta, y, x) = -beta (1 - beta) y":
                zero(sp.Matrix([alpha, rho, beta]).jacobian([beta, y, x]).det() + beta * (1 - beta) * y),
            "coefficient = -1/(beta (1 + y) x y)": zero(jacobian / (w * u1 * u3) + 1 / (beta * (1 + y) * x * y)),
            "inverse: y = -w/beta, x = u3/((1 - beta) y)": zero(u3 / ((1 - beta) * (-w / beta)) - x)}


def _legendre(n: int, a: float, b: float):
    t, wt = np.polynomial.legendre.leggauss(n)
    return 0.5 * (b - a) * t + 0.5 * (b + a), 0.5 * (b - a) * wt


def _panels(n: int, breaks):
    """Gauss-Legendre with n nodes on each interval between consecutive break points."""
    pieces = [_legendre(n, lo, hi) for lo, hi in zip(breaks[:-1], breaks[1:])]
    return np.concatenate([p[0] for p in pieces]), np.concatenate([p[1] for p in pieces])


def _loop(shift, f, eta: float, n: int = 100):
    """- oint_loop (1-x)^eta f(L) dx/x = i int_{-pi}^{pi} (1 + e^{-i phi})^eta f(i phi + shift) d phi.

    The factor vanishes like (pi - |phi|)^eta at the ends; phi = +-pi (1 - v^6) smooths that.
    """
    v, wt = _legendre(n, 0.0, 1.0)
    phi = np.concatenate([-pi * (1 - v ** 6), pi * (1 - v ** 6)])
    weights = np.concatenate([6 * pi * v ** 5 * wt, 6 * pi * v ** 5 * wt])
    values = f(1j * phi + np.asarray(shift)[..., None]) * (1 + np.exp(-1j * phi)) ** eta
    return 1j * np.tensordot(values, weights, axes=([-1], [0]))


def _holomorphic_part(beta, y, f, eta: float, one_minus_beta=None):
    """(1-beta)^eta (1+y)^(-1) times the loop integral: holomorphic in |beta| < 1, |y| < 1.
    `one_minus_beta` may be given separately where beta is within rounding of 1."""
    rest = 1 - beta if one_minus_beta is None else one_minus_beta
    return rest ** eta / (1 + y) * _loop(-np.log(rest) - np.log1p(y), f, eta)


def _segment(R: float, eta: float, n: int):
    """Nodes and weights for int_0^R a^(eta-1) (.) da, exact for the constant part at any eta.

    With a = e^t the integrand is e^(eta t) h(e^t). Below a = 1e-13 R the function h is h(0) to
    rounding, and that part is h(0) a^eta/eta: one node at a = 0. The rest is Gauss-Legendre in t.
    """
    top = np.log(R)
    t, wt = _panels(n, [top - 30.0, top - 16.0, top - 8.0, top - 4.0, top - 2.0, top - 1.0, top])
    return np.concatenate([[0.0], np.exp(t)]), np.concatenate([[np.exp(eta * (top - 30.0)) / eta], wt * np.exp(eta * t)])


def _circle(R: float, eta: float, n: int):
    """Nodes and weights for oint_{|a|=R} a^(eta-1) (.) da, the power continued from argument 0."""
    t, wt = _panels(n, np.linspace(0.0, 2 * pi, 13))
    a = R * np.exp(1j * t)
    return a, wt * R ** (eta - 1) * np.exp(1j * (eta - 1) * t) * 1j * a


def _tail(lower: float, upper: float | None, eta: float, n: int):
    """Nodes and weights for int_lower^upper a^(eta-1) (.) da; upper None means infinity.

    To infinity a = lower e^s, to a finite end a = upper - (upper - lower) e^(-s): in both the
    integrands met here decay exponentially in s, at a rate of at least 0.3. For the finite end
    the third value returned is upper - a, kept separately because a rounds to upper.
    """
    s, wt = _panels(n, [0.0, 1.0, 2.5, 5.0, 9.0, 16.0, 28.0, 48.0, 78.0, 120.0])
    if upper is None:
        a = lower * np.exp(s)
        return a, wt * a ** eta
    gap = (upper - lower) * np.exp(-s)
    a = upper - gap
    return a, wt * gap * a ** (eta - 1), gap


def decomposition(f, eta: float, R: float = 0.5, n: int = 20) -> dict:
    """The four terms of step 3 for the weight f(L), L = log z.

    Returns the torus period P, the two terms with one circle, the term with none, their sum
    with the factors 1/(e^(2 pi i eta) - 1), and the same integral over the real chain
    computed directly, with the square (0,R)^2 as a separate entry. n is the number of
    Gauss-Legendre nodes on each panel of the quadratures.
    """
    if not 0 < eta < 1:
        raise ValueError("need 0 < eta < 1")
    if not 0 < R < 1:
        raise ValueError("need 0 < R < 1")
    factor = np.exp(2j * pi * eta) - 1
    seg_b, seg_wb = _segment(R, eta, n)
    cir, cir_w = _circle(R, eta, n)
    far_b, far_wb, far_gap = _tail(R, 1.0, eta, n)
    far_y, far_wy = _tail(R, None, eta, n)

    def integral(beta, wb, y, wy):
        B, Y = np.meshgrid(beta, y, indexing="ij")
        rest = np.broadcast_to(far_gap[:, None], B.shape) if beta is far_b else None
        return complex(np.einsum("i,j,ij->", wb, wy, _holomorphic_part(B, Y, f, eta, rest)))

    P = integral(cir, cir_w, cir, cir_w)
    E_beta = integral(cir, cir_w, far_y, far_wy)        # circle in beta, real segment (R, oo) in y
    E_y = integral(far_b, far_wb, cir, cir_w)           # real segment (R, 1) in beta, circle in y
    G = integral(far_b, far_wb, far_y, far_wy)
    square = integral(seg_b, seg_wb, seg_b, seg_wb)
    real_chain = (square + integral(seg_b, seg_wb, far_y, far_wy) + integral(far_b, far_wb, seg_b, seg_wb) + G)
    regularised = P / factor ** 2 + (E_beta + E_y) / factor + G
    return {"eta": eta, "R": R, "torus": P, "one_circle": [E_beta, E_y], "no_circle": G,
            "regularised": regularised, "real_chain": real_chain, "square": square,
            "torus_over_factor_squared": P / factor ** 2}


def far_propagator_bound(R: float, T: float) -> float:
    """An upper bound for |x04^2/t - 1| on |beta|, |y| <= R, |x| = 1 and every transverse angle
    (s = -1, t = -T): x04^2/t = 1 - beta + alpha (1 + beta/T) + rho/T - (c/T) sqrt(rho) cos(vartheta),
    c = 2 sqrt(T (1 + T)), with alpha = y (x + beta (1 - x)) and rho = beta (1 - beta)(1 - x) y."""
    alpha, rho = R * (1 + 2 * R), 2 * R * R * (1 + R)
    return R + alpha * (1 + R / T) + rho / T + 2 * np.sqrt(T * (1 + T)) / T * np.sqrt(rho)


def _full_part(beta, y, f, eta: float, T: float, n_phi: int = 60, n_theta: int = 24):
    """The holomorphic part for the full integrand: as `_holomorphic_part`, with the weight
    f(L + log r)/r, r = x04^2/t, averaged over the transverse angle with density sin^(2 eta)."""
    v, wv = _legendre(n_phi, 0.0, 1.0)
    phi = np.concatenate([-pi * (1 - v ** 6), pi * (1 - v ** 6)])
    w_phi = np.concatenate([6 * pi * v ** 5 * wv] * 2)
    theta, w_theta = _legendre(n_theta, 0.0, pi)
    w_theta = w_theta * np.sin(theta) ** (2 * eta)
    w_theta = w_theta / w_theta.sum()
    x = -np.exp(-1j * phi)[:, None]
    B, Y = beta[..., None, None], y[..., None, None]
    alpha = Y * (x + B * (1 - x))
    rho = B * (1 - B) * (1 - x) * Y
    ratio = (1 - B) + alpha * (1 + B / T) + rho / T - 2 * np.sqrt(T * (1 + T)) / T * np.sqrt(rho) * np.cos(theta)
    L = 1j * phi[:, None] - np.log(1 - B) - np.log1p(Y) + np.log(ratio)
    values = f(L) / ratio * (1 + np.exp(-1j * phi))[:, None] ** eta
    inner = np.tensordot(values, w_theta, axes=([-1], [0]))
    return (1 - beta) ** eta / (1 + y) * 1j * np.tensordot(inner, w_phi, axes=([-1], [0]))


def full_near_end(f, eta: float, R: float, T: float, n: int = 14) -> dict:
    """Proposition T' of GATE_6_GLOBAL section 7: the full integrand next to the cusp.

    With the far propagator and the exact cross-ratio restored (s = -1, t = -T) and the
    transverse angle integrated, the form is the model form times a function holomorphic in
    (beta, y) near the corner, so the regulated square (0, R)^2 again equals the torus term.
    Returns both, and the square of the model for comparison.
    """
    if not 0 < eta < 1 or not T > 0:
        raise ValueError("need 0 < eta < 1 and T > 0")
    if not 0 < R < 1 or far_propagator_bound(R, T) >= 1:
        raise ValueError("R is too large: the bound on |x04^2/t - 1| must be below 1")
    seg, w_seg = _segment(R, eta, n)
    cir, w_cir = _circle(R, eta, n)

    def integral(b, wb):
        B, Y = np.meshgrid(b.astype(complex), b.astype(complex), indexing="ij")
        return complex(np.einsum("i,j,ij->", wb, wb, _full_part(B, Y, f, eta, T)))

    def model(b, wb):
        B, Y = np.meshgrid(b, b, indexing="ij")
        return complex(np.einsum("i,j,ij->", wb, wb, _holomorphic_part(B, Y, f, eta)))

    return {"eta": eta, "R": R, "T": T, "bound": far_propagator_bound(R, T),
            "square": integral(seg, w_seg), "torus_over_factor_squared": integral(cir, w_cir) / (np.exp(2j * pi * eta) - 1) ** 2,
            "model_square": model(seg, w_seg)}


def closed_form_power(p: float, eta: float) -> complex:
    """T^L_eta[z^p] = 2 pi i Gamma(1+eta) Gamma(eta)^2 Gamma(1+p-eta) / (Gamma(1+p)^2 Gamma(1+2 eta-p)),
    as the product of the three Beta integrals (CUSP_LOCAL_MODEL section 8)."""
    from scipy.special import beta as B
    from scipy.special import gamma

    loop = 2j * pi * gamma(1 + eta) / (gamma(1 + p) * gamma(1 + eta - p))      # i int (1+e^{-i phi})^eta e^{i p phi}
    return complex(B(eta, 1 + eta - p) * B(eta, 1 + p - eta) * loop)


def report(weight_logs=(pi ** 2, 0.0, 1.0), amplitude: float = 0.0, exponent: float = 0.0,
           etas=(0.3, 0.1, 0.01), R: float = 0.5) -> dict:
    """Plain numbers for the solver: the decomposition at several eta, and the limit."""
    logs = [float(c) for c in weight_logs]

    def f(L):
        value = sum(c * L ** k for k, c in enumerate(logs))
        return value + amplitude * np.exp(exponent * L) if amplitude else value

    from .solver import log_moment, sinc

    mean = sum(c * log_moment(k) for k, c in enumerate(logs)) + amplitude * sinc(exponent)
    rows = []
    for eta in etas:
        d = decomposition(f, float(eta), R)
        pair = lambda v: [float(np.real(v)), float(np.imag(v))]
        rows.append({"eta": float(eta), "real_chain": pair(d["real_chain"]), "regularised": pair(d["regularised"]),
                     "difference": float(abs(d["real_chain"] - d["regularised"])),
                     "square_minus_torus_term": float(abs(d["square"] - d["torus_over_factor_squared"])),
                     "torus_period_over_2pi_i_cubed": pair(d["torus"] / (2j * pi) ** 3),
                     "eta_squared_times_integral_over_2pi_i": pair(eta ** 2 * d["real_chain"] / (2j * pi))})
    return {"R": R, "circle_mean": float(mean), "identities": resolution_identities(), "rows": rows}
