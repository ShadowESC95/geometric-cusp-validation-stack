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

Everything above is the model. For the full integrand, after the transverse angle is integrated,
the reduced form has the same structure at the three corners of an edge piece: `full_near_end`
next to the cusp (Proposition T') and `far_end_corner` at the next cusp (Proposition T2).
`keyhole_tube` checks that the keyhole chain in a tube around the edge is the product chain
plus a chain on the boundary of the tube (Proposition A2),
`edge_piece_against_corners` compares a whole edge piece with the three corner terms,
`chart_dictionary` relates the resolved coordinates to the weighted chart, and
`lorentzian_modulus_density` measures the convergence of the model integral on the rotated ray
of Theorem A. The reduction of the contour of GATE_6_CONTOUR to these forms is not treated.
"""
from __future__ import annotations

from math import pi

import numpy as np


def transverse_segment_weight(eta: float):
    """The weight of the transverse segment of Lemma P: with the D-dimensional measure
    (pi^eta/Gamma(eta)) mu^(eta-1) d mu, the segment n = sqrt(sigma) t, mu = sigma (1 - t^2), |t| <= 1, carries
    pi^(eta+1/2)/Gamma(eta+1/2) sigma^(eta-1/2) d sigma. The constant is 1 at eta = 0."""
    import mpmath as mp

    return mp.pi ** (eta + mp.mpf(1) / 2) / mp.gamma(eta + mp.mpf(1) / 2)


def transverse_segment_checks(T: float = 1.7, eta: float = 0.3, R_b: float = 0.05, R_Y: float = 0.02,
                              points: int = 40, trials: int = 12, seed: int = 3, dps: int = 40) -> dict:
    """The checks of Lemma P (GATE_6_GLOBAL section 7), as the largest deviations found.

    constant           the segment integral against transverse_segment_weight, three eta and three sigma
    jacobian           sigma^(eta-1/2) d kappa d sigma against rho^eta sin^(2 eta) theta d rho d theta, with
                       kappa - kappa_c = sqrt(rho) cos theta, sigma = rho sin^2 theta, at complex points
    monodromy_point    one turn of sigma: the point of parameter t ends at the start of parameter -t
    monodromy_factor   the factor of mu^(eta-1), times -1 for the reversed segment, against e^(2 pi i (eta-1/2))
    corner2_on_segments, corner2_invariants
                       the corner-2 chain of Proposition T'' (x2 frame, s = -1, t = -T, centre
                       kappa_* = b sqrt(T/(T+1)), alpha = alpha_4 + b Y): its points lie on the segments over Z,
                       and x03^2 - mu = b^2 x Y, x04^2 - mu = -(T+1-b) b Y on it
    corner2_alpha_spread
                       the relative spread of alpha over one corner-2 disc (it is not a disc centred at 0)"""
    import mpmath as mp

    rng = np.random.default_rng(seed)
    with mp.workdps(dps):
        T, eta0 = mp.mpf(T), mp.mpf(eta)
        out = {}
        worst = mp.mpf(0)
        for e in (mp.mpf("0.3"), mp.mpf("0.1"), mp.mpf("0.45")):
            # int_{-1}^{1} (1 - t^2)^(e-1) dt, with 1 - t^2 = u^(1/e) on each half
            beta_int = mp.quad(lambda u: 1 / mp.sqrt(1 - u ** (1 / e)), [0, 1]) / e
            for sigma in (mp.mpf("0.7"), mp.mpc("0.4", "0.3"), mp.mpc("-0.5", "0.2")):
                value = mp.pi ** e / mp.gamma(e) * sigma ** (e - 1) * mp.sqrt(sigma) * beta_int
                worst = max(worst, abs(value / (transverse_segment_weight(e) * sigma ** (e - mp.mpf(1) / 2)) - 1))
        out["constant"] = float(worst)

        worst = mp.mpf(0)
        for rho, theta in ((mp.mpc("0.3", "0.2"), mp.mpc("0.7", "0.1")), (mp.mpc("-0.2", "0.5"), mp.mpc("2.1", "-0.2")),
                           (mp.mpf("0.45"), mp.mpf("1.3"))):
            kap = lambda r, th: mp.sqrt(r) * mp.cos(th)
            sig = lambda r, th: r * mp.sin(th) ** 2
            J = (mp.diff(kap, (rho, theta), (1, 0)) * mp.diff(sig, (rho, theta), (0, 1))
                 - mp.diff(kap, (rho, theta), (0, 1)) * mp.diff(sig, (rho, theta), (1, 0)))
            s = sig(rho, theta)
            lhs = mp.exp((eta0 - mp.mpf(1) / 2) * mp.log(s)) * J
            rhs = mp.exp(eta0 * mp.log(rho)) * mp.exp(2 * eta0 * mp.log(mp.sin(theta)))
            # the two sides use different branches of the powers; compare up to a constant phase e^(i pi k eta)
            ratio = lhs / rhs
            k = mp.nint(mp.im(mp.log(ratio)) / (mp.pi * eta0)) if abs(mp.im(mp.log(ratio))) > 1e-30 else 0
            worst = max(worst, abs(ratio / mp.expj(mp.pi * eta0 * k) - 1))
        out["jacobian"] = float(worst)

        sigma0, t0, steps = mp.mpc("0.3", "0.2"), mp.mpf("0.37"), 400
        root, logmu = mp.sqrt(sigma0), mp.log(sigma0 * (1 - t0 ** 2))
        for k in range(1, steps + 1):
            sk = sigma0 * mp.expj(2 * mp.pi * k / steps)
            r = mp.sqrt(sk)
            root = r if abs(r - root) < abs(r + root) else -r
            logmu += mp.log(sk / (sigma0 * mp.expj(2 * mp.pi * (k - 1) / steps)))
        out["monodromy_point"] = float(abs(root * t0 - mp.sqrt(sigma0) * (-t0)))
        gain = logmu - mp.log(sigma0 * (1 - t0 ** 2))
        factor = -mp.exp((eta0 - 1) * gain)
        out["monodromy_factor"] = float(abs(factor - mp.expj(2 * mp.pi * (eta0 - mp.mpf(1) / 2))))

        c = 2 * mp.sqrt(T * (1 + T))
        on, inv, spread = mp.mpf(0), mp.mpf(0), mp.mpf(0)
        for _ in range(trials):
            b = mp.mpf(R_b) * mp.expj(2 * mp.pi * rng.random())
            Y = mp.mpf(R_Y) * mp.expj(2 * mp.pi * rng.random())
            x = mp.expj(2 * mp.pi * rng.random())
            beta = 1 - b
            rho2 = b ** 2 * (T + 1 - b) * (1 - x) * Y / (T + 1)
            s2, centre = mp.sqrt(rho2), b * mp.sqrt(T / (T + 1))
            alphas = []
            for _ in range(points):
                rr, ph = mp.sqrt(rng.random()), 2 * mp.pi * rng.random()
                w1, w2 = rr * mp.cos(ph), rr * mp.sin(ph)
                y1, y2, mu = centre + s2 * w1, s2 * w2, rho2 * (1 - w1 ** 2 - w2 ** 2)
                rho = y1 * y1 + y2 * y2 + mu
                alpha = (-T * b - rho + c * y1) / (T + beta) + b * Y
                alphas.append(alpha)
                w = -alpha * beta - rho
                u3 = w + alpha
                x4 = -T * (1 - beta) - alpha * (T + beta) - rho + c * y1
                inv = max(inv, abs(u3 - b ** 2 * x * Y) / abs(b ** 2 * Y), abs(x4 + (T + 1 - b) * b * Y) / abs(b * Y))
                sigma = rho - y1 ** 2
                t = y2 / mp.sqrt(sigma)
                on = max(on, abs(mp.im(t)), max(abs(mp.re(t)) - 1, 0), abs(mu - sigma * (1 - t ** 2)) / abs(sigma))
            spread = max(spread, max(abs(a - alphas[0]) for a in alphas) / abs(alphas[0]))
        out.update(corner2_on_segments=float(on), corner2_invariants=float(inv), corner2_alpha_spread=float(spread))
    return out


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


def _transverse(eta: float, n: int):
    """Nodes and normalised weights for the average over the transverse angle, whose density is
    sin^(2 eta) on (0, pi): Gauss-Gegenbauer in cos(theta), exact for polynomials in cos(theta)
    of degree below 2 n."""
    from scipy.special import roots_gegenbauer

    u, weight = roots_gegenbauer(n, eta)
    return np.arccos(u), weight / weight.sum()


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


def far_propagator_ratio(beta, y, x, theta, T: float):
    """r = x04^2/t in the resolved coordinates (s = -1, t = -T), theta the transverse angle against
    the far edge. The full cross-ratio is r times that of the model. On the product chain of the
    model (0 < beta < 1, y > 0, |x| = 1) it vanishes exactly at x = -1 on a surface, and inside the
    unit disc of x its zero runs over [-1, 0].

    With T < -1 it is x04^2/t for s = -1 and the timelike t = |T| (CUSP_LOCAL_MODEL section 14):
    there x04^2 = |T| (1 - beta) + alpha (|T| - beta) - rho + 2 sqrt(|T| (|T| - 1)) kappa."""
    alpha = y * (x + beta * (1 - x))
    rho = beta * (1 - beta) * (1 - x) * y
    return (1 - beta) + alpha * (1 + beta / T) + rho / T - 2 * np.sqrt(T * (1 + T)) / T * np.sqrt(rho) * np.cos(theta)


def lorentzian_modulus_density(beta: float, eta: float, psi: float = 1.0, p: float = 0.0,
                               panels: int = 48, order: int = 8) -> float:
    """The density in beta of the modulus of Omega_eta z^p on the chain of Theorem A.

    alpha and beta real, rho = r e^(i psi):  G(beta) = int_0^oo dr r^eta int d alpha
    |z|^p / (|w| |u1| |u3|). Near beta = 0 it behaves like |beta|^(eta - 1 - max(p, 0)) (with a
    logarithm at p = 0), so the chain is absolutely convergent there only for p < eta.
    """
    if beta == 0 or beta == 1 or not 0 < psi < pi:
        raise ValueError("need beta different from 0 and 1, and 0 < psi < pi")
    node, weight = np.polynomial.legendre.leggauss(order)
    ladder = 2.0 ** np.arange(0, 120)
    phase = np.exp(1j * psi)
    edges = np.linspace(-60.0, 60.0, panels + 1)
    total = 0.0
    for lo, hi in zip(edges[:-1], edges[1:]):
        for xq, wq in zip(0.5 * (hi - lo) * node + 0.5 * (hi + lo), 0.5 * (hi - lo) * weight):
            r = abs(beta) * np.exp(xq)
            rho = r * phase
            marks = []
            for zero in (-rho / beta, -1 - rho / beta, rho / (1 - beta)):       # of w, u1, u3 in alpha
                h = abs(zero.imag)
                marks += [zero.real + h * ladder, zero.real - h * ladder, [zero.real]]
            marks = np.unique(np.concatenate(marks))
            a, b = marks[:-1], marks[1:]
            keep = b - a > 1e-15 * (np.abs(a) + np.abs(b))
            a, b = a[keep], b[keep]
            alpha = 0.5 * (b - a)[:, None] * node + 0.5 * (b + a)[:, None]
            w = -alpha * beta - rho
            m0, m1, m3 = np.abs(w), np.abs(w - beta), np.abs(w + alpha)
            inner = np.sum(0.5 * (b - a)[:, None] * weight * (m0 / (m1 * m3)) ** p / (m0 * m1 * m3))
            total += wq * r ** (1 + eta) * inner
    return float(total)


def _full_part(beta, y, f, eta: float, T: float, n_phi: int = 60, n_theta: int = 24):
    """The holomorphic part for the full integrand: as `_holomorphic_part`, with the weight
    f(L + log r)/r, r = x04^2/t, averaged over the transverse angle with density sin^(2 eta)."""
    v, wv = _legendre(n_phi, 0.0, 1.0)
    phi = np.concatenate([-pi * (1 - v ** 6), pi * (1 - v ** 6)])
    w_phi = np.concatenate([6 * pi * v ** 5 * wv] * 2)
    theta, w_theta = _transverse(eta, n_theta)
    x = -np.exp(-1j * phi)[:, None]
    B, Y = beta[..., None, None], y[..., None, None]
    ratio = far_propagator_ratio(B, Y, x, theta, T)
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


def _angles(eta: float, n_phi: int, n_theta: int):
    v, wv = _legendre(n_phi, 0.0, 1.0)
    phi = np.concatenate([-pi * (1 - v ** 6), pi * (1 - v ** 6)])
    w_phi = np.concatenate([6 * pi * v ** 5 * wv] * 2)
    theta, w_theta = _transverse(eta, n_theta)
    return phi, w_phi, theta, w_theta


def _far_corner_part(corner: int, b, Y, f, eta: float, T: float, n_phi: int = 50, n_theta: int = 20):
    """The holomorphic part at a corner of the far end beta -> 1 (the next cusp), full integrand.

    b = 1 - beta is the dilation about the cusp x_3; the form is b^(2 eta - 1) Y^(eta - 1) times this.
    corner 1, the edge (2,3): alpha = b A, rho = b^2 P, A = Y (1 - b (1 - x)), P = (1 - b)(1 - x) Y,
        x04^2 = -b T N with N = 1 at Y = 0.
    corner 2, the edge (3,4), which runs from x_3 at beta = 1 to x_4 at beta = -T: the transverse
        position is v* + b V with
        v* = b sqrt(T/(T+1)) e, alpha = alpha_4 + b Y, |V|^2 = (T+1-b)(1-x) Y/(T+1); then
        u3 = b^2 x Y, x04^2 = -(T+1-b) b Y, and w = -b W with W = T/(T+1) at the corner.
    """
    phi, w_phi, theta, w_theta = _angles(eta, n_phi, n_theta)
    x = -np.exp(-1j * phi)[:, None]
    B, Yy = b[..., None, None], Y[..., None, None]
    c = 2 * np.sqrt(T * (1 + T))
    twist = (1 + np.exp(-1j * phi))[:, None] ** eta
    if corner == 1:
        A = Yy * (1 - B * (1 - x))
        P = (1 - B) * (1 - x) * Yy
        N = (T + (T + 1) * A - c * np.sqrt(P) * np.cos(theta) + B * (P - A)) / T
        values = f(1j * phi[:, None] - np.log1p(B * Yy) + np.log(N)) / N * twist
        front = (1 - b) ** (eta - 1) / (1 + b * Y)
    else:
        P2 = (T + 1 - B) * (1 - x) * Yy / (T + 1)
        k = np.sqrt(T / (T + 1))
        r = k * k + 2 * k * np.sqrt(P2) * np.cos(theta) + P2          # rho / b^2
        kappa = k + np.sqrt(P2) * np.cos(theta)                     # kappa / b
        a = (-T - B * r + c * kappa) / (T + 1 - B) + Yy             # alpha / b
        W = a * (1 - B) + B * r                                     # -w / b
        u1 = -B * W - (1 - B)
        values = f(1j * phi[:, None] + np.log(-W * (T + 1 - B) / (u1 * T))) * (-T / ((T + 1) * W * u1)) * twist
        front = ((T + 1 - b) / (T + 1)) ** eta
    inner = np.tensordot(values, w_theta, axes=([-1], [0]))
    return front * 1j * np.tensordot(inner, w_phi, axes=([-1], [0]))


def far_end_corner(f, eta: float, T: float, corner: int, R_b: float = 0.1, R_Y: float = 0.02, n: int = 12) -> dict:
    """Proposition T2 of GATE_6_GLOBAL section 7: a corner of the far end of an edge piece.

    There the dilation b about the next cusp has the exponent 2 eta and the collinear coordinate Y
    the exponent eta, so the regulated rectangle (0, R_b) x (0, R_Y) equals the torus divided by
    (e^(4 pi i eta) - 1)(e^(2 pi i eta) - 1). Returns both and the torus period.
    """
    if corner not in (1, 2):
        raise ValueError("corner is 1 (the edge) or 2 (the next edge)")
    if not 0 < eta < 0.5 or not T > 0 or not 0 < R_b <= 0.3 or not 0 < R_Y <= 0.05 * min(1.0, T):
        raise ValueError("need 0 < eta < 1/2, T > 0, R_b <= 0.3 and R_Y <= 0.05 min(1, T)")
    seg_b, w_seg_b = _segment(R_b, 2 * eta, n)
    cir_b, w_cir_b = _circle(R_b, 2 * eta, n)
    seg_y, w_seg_y = _segment(R_Y, eta, n)
    cir_y, w_cir_y = _circle(R_Y, eta, n)

    def integral(bb, wb, yy, wy):
        Bm, Ym = np.meshgrid(bb.astype(complex), yy.astype(complex), indexing="ij")
        return complex(np.einsum("i,j,ij->", wb, wy, _far_corner_part(corner, Bm, Ym, f, eta, T)))

    torus = integral(cir_b, w_cir_b, cir_y, w_cir_y)
    factor = (np.exp(4j * pi * eta) - 1) * (np.exp(2j * pi * eta) - 1)
    return {"eta": eta, "T": T, "corner": corner, "rectangle": integral(seg_b, w_seg_b, seg_y, w_seg_y),
            "torus": torus, "torus_over_factors": torus / factor}


def bidisc_excursion_bound(end: str, R_b: float, R_Y: float, T: float) -> float:
    """Lemma T4 of GATE_6_GLOBAL: a bound for |L - log(-1/x)| on the closed bidisc |b| <= R_b, |Y| <= R_Y
    (|beta| <= R_b, |y| <= R_Y at the near end), every x on the loop and every transverse term s, complex, with |s|
    up to its supremum (real angles included), for the integrands of Propositions T' and T''. A weight holomorphic
    on a neighbourhood of {dist(L, [-i pi, i pi]) <= bound} then satisfies the compact rectangle-torus identity of
    each corner (not the identity for the closed corner chain, whose tails leave the segment).
    `end` is "near", "corner1" or "corner2"; the radii must lie in (0, 1). Returns inf where an inner quantity
    reaches 1, so that the bound does not apply."""
    if not T > 0 or not 0 < R_b < 1 or not 0 < R_Y < 1:
        raise ValueError("need T > 0 and both radii in (0, 1)")
    c = 2 * np.sqrt(T * (1 + T))
    if end == "near":
        rho = 2 * R_b * (1 + R_b) * R_Y
        q = (R_Y * (1 + 2 * R_b) * (1 + R_b / T) + rho / T + c / T * np.sqrt(rho)) / (1 - R_b)
        return float(-np.log(1 - R_Y) - np.log(1 - q)) if q < 1 else np.inf
    if end == "corner1":
        p1 = 2 * (1 + R_b) * R_Y
        n1 = (1 + 1 / T) * R_Y * (1 + 2 * R_b) + c / T * np.sqrt(p1) + R_b * (p1 + R_Y * (1 + 2 * R_b)) / T
        return float(-np.log(1 - n1) - np.log(1 - R_b * R_Y)) if n1 < 1 else np.inf
    if end != "corner2":
        raise ValueError("end is 'near', 'corner1' or 'corner2'")
    k = np.sqrt(T / (T + 1))
    p2 = 2 * R_Y * (T + 1 + R_b) / (T + 1)
    dr = 2 * k * np.sqrt(p2) + p2
    da = (R_b * dr + c * np.sqrt(p2)) / (T + 1 - R_b) + R_Y
    dW = (1 + R_b) * da + R_b * dr
    w = dW * (T + 1) / T
    v = R_b * dW * (T + 1) / (T + 1 - R_b)
    if v >= 1 or (w + v) / (1 - v) >= 1:
        return np.inf
    return float(-np.log(1 - (w + v) / (1 - v)))


def bidisc_excursion(end: str, b, Y, phi, theta, T: float):
    """Delta = L - i phi at the points (b, Y) (or (beta, y) at the near end), x = -e^{-i phi}, real transverse angle
    theta, for the full integrand (Propositions T' and T''; principal branches, continued from Delta = 0 on the edge
    divisor). Shape: broadcast(b, Y) + (len(phi), len(theta))."""
    c = 2 * np.sqrt(T * (1 + T))
    x = -np.exp(-1j * np.asarray(phi, dtype=float))[:, None]
    B, Yy = np.asarray(b, dtype=complex)[..., None, None], np.asarray(Y, dtype=complex)[..., None, None]
    th = np.asarray(theta, dtype=float)[None, :]
    if end == "near":
        return -np.log(1 - B) - np.log1p(Yy) + np.log(far_propagator_ratio(B, Yy, x, th, T))
    if end == "corner1":
        A = Yy * (1 - B * (1 - x))
        P = (1 - B) * (1 - x) * Yy
        N = (T + (T + 1) * A - c * np.sqrt(P) * np.cos(th) + B * (P - A)) / T
        return np.log(N) - np.log1p(B * Yy)
    P2 = (T + 1 - B) * (1 - x) * Yy / (T + 1)
    k = np.sqrt(T / (T + 1))
    r = k * k + 2 * k * np.sqrt(P2) * np.cos(th) + P2
    a = (-T - B * r + c * (k + np.sqrt(P2) * np.cos(th))) / (T + 1 - B) + Yy
    W = a * (1 - B) + B * r
    return np.log(-W * (T + 1 - B) / ((-B * W - (1 - B)) * T))


def tube_bound(beta: float, radius: float, T: float) -> float:
    """An upper bound for |x04^2/(t (1 - beta)) - 1| on |y| <= radius, |x| <= 1 and every transverse
    angle, at a real position 0 < beta < 1 along the edge.

    With T < -1 (the timelike piece of `far_propagator_ratio`) the value returned is the larger of
    that bound and 2 radius + (c'/|T|) sqrt(2 beta radius/(1 - beta)), c' = 2 sqrt(|T| (|T| - 1)):
    below 1, the second puts the zero of x04^2 at a real x > 1 for 0 < rho < 2 beta (1 - beta) radius."""
    alpha, rho = radius * (1 + 2 * beta), 2 * beta * (1 - beta) * radius
    c_over_t = 2 * np.sqrt(abs(T * (1 + T))) / abs(T)
    bound = (alpha * abs(1 + beta / T) + rho / abs(T) + c_over_t * np.sqrt(rho)) / (1 - beta)
    if T < 0:
        bound = max(bound, 2 * radius + c_over_t * np.sqrt(2 * beta * radius / (1 - beta)))
    return bound


def tube_bound_far(b: float, radius: float, T: float) -> float:
    """In the coordinates (b, Y, x) of the edge (3,4), 0 < b < T + 1: an upper bound for both
    |W/W_0 - 1| and |x01^2/x01^2_0 - 1| on |Y| <= radius, |x| <= 1 and every transverse angle,
    where W = -x02^2/b, W_0 = T/(T+1) and x01^2_0 = -(1 - b/(T+1)) are the values at Y = 0."""
    c, k = 2 * np.sqrt(T * (1 + T)), np.sqrt(T / (T + 1))
    step = np.sqrt(2 * radius * (T + 1 - b) / (T + 1))                 # bounds |sqrt(P2) cos(theta)|
    d_r = 2 * k * step + step ** 2
    d_a = (b * d_r + c * step) / abs(T + 1 - b) + radius
    d_w = d_a * abs(1 - b) + b * d_r
    return max(d_w * abs((T + 1) / T), b * d_w / (1 - b / (T + 1)))


def slice_integrals(f, T: float, beta: float, rho: float, theta: float, centre: float = 0.3, n: int = 16) -> dict:
    """Part 1 of Proposition A2 at one slice: the integral over real alpha, with -i0, of
    t f(L)/(x01^2 x02^2 x03^2 x04^2) at fixed beta, rho and transverse angle, against the same
    integrand over the loop H in x (the circle through 1 with the given centre) at the same rho.

    The real line is turned by 45 degrees about a point between the zeros, so that it passes
    above the zeros of x01^2, x02^2, x04^2 and below that of x03^2 (the integrand decays like
    |alpha|^(-4) and has no other singularity), with the logarithm continued along it; nothing
    of the resolved coordinates enters that number. s = -1, t = -T.
    """
    if not 0 < beta < 1 or not rho > 0 or not T > 0 or not 0 <= centre < 0.5:
        raise ValueError("need 0 < beta < 1, rho > 0, T > 0 and 0 <= centre < 1/2")
    c = 2 * np.sqrt(T * (1 + T))
    kappa = np.sqrt(rho) * np.cos(theta)
    a_w, a_1, a_3 = -rho / beta, -1 - rho / beta, rho / (1 - beta)
    a_4 = (-T * (1 - beta) - rho + c * kappa) / (T + beta)
    if not max(a_w, a_4) < a_3:
        raise ValueError("the zeros of x03^2 and x04^2 coincide or are in the wrong order")
    middle, h = 0.5 * (max(a_w, a_4) + a_3), 0.5 * (a_3 - max(a_w, a_4))

    def integrand(alpha):
        log = (np.log(alpha - a_w) + np.log(beta) + np.log(alpha - a_4) + np.log(T + beta)
               - np.log(alpha - a_1) - np.log(beta) - np.log(a_3 - alpha) - np.log(1 - beta) - np.log(T))
        product = beta * (alpha - a_w) * beta * (alpha - a_1) * (1 - beta) * (alpha - a_3) * (-(T + beta)) * (alpha - a_4)
        return -T * f(log) / product

    v, wv = _panels(n, np.linspace(0.0, np.log(1e13 / h), 40))
    reach, jac = h * np.expm1(v), h * np.exp(v) * wv
    tilt = np.exp(-0.25j * pi)                    # the line through the middle at 45 degrees: above on the left, below on the right
    real_line = complex(tilt * (np.sum(jac * integrand(middle - reach * tilt)) + np.sum(jac * integrand(middle + reach * tilt))))

    v, wv = _panels(n, np.linspace(0.0, 1.0, 13))          # phi = +-pi (1 - v^6): the loop is fine near x = 1
    phi = np.concatenate([-pi * (1 - v ** 6), pi * (1 - v ** 6)])
    w_phi = np.concatenate([6 * pi * v ** 5 * wv] * 2)
    x = centre - (1 - centre) * np.exp(-1j * phi)
    dx = 1j * (1 - centre) * np.exp(-1j * phi) * w_phi
    y = rho / (beta * (1 - beta) * (1 - x))
    alpha = y * (x + beta * (1 - x))
    w, u1, u3 = -beta * y, -beta * (1 + y), (1 - beta) * x * y
    u4 = -T * (1 - beta) - alpha * (T + beta) - rho + c * kappa
    L = np.log(-1 / x) - np.log(1 - beta) - np.log1p(y) + np.log(u4 / (-T))
    loop = complex(-np.sum(dx * rho / (beta * (1 - beta) * (1 - x) ** 2) * (-T) * f(L) / (w * u1 * u3 * u4)))
    return {"real_line": real_line, "loop": loop, "difference": abs(real_line - loop),
            "zeros": [float(a_1), float(a_w), float(a_4), float(a_3)]}


def _graded(a: float, b: float, h: float, n: int = 30):
    """Nodes on [a, b], graded geometrically towards a on the scale h."""
    v, wv = _panels(24, np.linspace(0.0, np.log1p((b - a) / h), n + 1))
    return a + h * np.expm1(v), h * np.exp(v) * wv


def tube_join(f, T: float, beta: float, rho: float, theta: float, tube: str = "23", radius: float = 0.02,
              circle: float | None = None, control: str | None = None, centre: float = 0.3) -> dict:
    """Lemma A‴ (GATE_6_GLOBAL section 7) at one real base point of the edge piece 0 < beta < 1: the integral over
    the joined fibre F_b, oriented like the real alpha line, of t f(L)/(x01^2 x02^2 x03^2 x04^2) (s = -1, t = -T).

    F_b is A″'s loop H (the vertical line Re alpha = alpha_c + (alpha_3 - alpha_c)/(2 (1 - centre))) inside the tube
    |alpha - alpha_c| < radius, run downward; R's keyhole (the lips along (alpha_3, oo) with the branch of each side,
    and the circle |u3| = circle, that is |alpha - alpha_3| = circle/(1 - beta)) outside it; and the arcs of the
    tube boundary, run counterclockwise about alpha_c, between them. The tube is around (2,3) (alpha_c = alpha_2)
    or around (3,4) (alpha_c = alpha_4). The default circle is R's, min(0.002 (b^2 + rho/beta), 0.1^2 0.02/5).
    control "arcs" leaves the arcs out and "lips" exchanges the branches of the two lips; both must change the
    value. Returns the value, slice_integrals' integral over the real line (which uses neither the tube nor H),
    the case, and s = (alpha_3 - alpha_c)/radius."""
    if tube not in ("23", "34"):
        raise ValueError("tube is '23' or '34'")
    c = 2 * np.sqrt(T * (1 + T))
    a_w, a_1, a_3 = -rho / beta, -1 - rho / beta, rho / (1 - beta)
    a_4 = (-T * (1 - beta) - rho + c * np.sqrt(rho) * np.cos(theta)) / (T + beta)
    if not max(a_w, a_4) < a_3:
        raise ValueError("the zeros of x03^2 and x04^2 coincide or are in the wrong order")
    cen = a_w if tube == "23" else a_4
    if circle is None:
        circle = min(0.002 * ((1 - beta) ** 2 + rho / beta), 0.1 ** 2 * 0.02 / 5)
    r_al = circle / (1 - beta)
    sign = -1 if control == "lips" else 1

    def g(alpha, side=0):
        l3 = np.log(a_3 - alpha) if side == 0 else np.log(np.abs(alpha - a_3)) - 1j * pi * side * sign
        log = (np.log(alpha - a_w) + np.log(alpha - a_4) + np.log(T + beta) - np.log(alpha - a_1) - l3
               - np.log(1 - beta) - np.log(T))
        product = beta * (alpha - a_w) * beta * (alpha - a_1) * (1 - beta) * (alpha - a_3) * (-(T + beta)) * (alpha - a_4)
        return -T * f(log) / product

    def lip(A, side):                                  # from A to +oo along the cut, rightward
        u, w = _graded(0.0, 1e13 * max(1.0, abs(A)), max(min(abs(A - a_3), r_al), 1e-14), 60)
        return np.sum(w * g(A + u, side))

    def circ(psi0, psi1):                              # about alpha_3, counterclockwise
        q, w = _panels(24, np.linspace(psi0, psi1, 13))
        return np.sum(w * 1j * r_al * np.exp(1j * q) * g(a_3 + r_al * np.exp(1j * q)))

    def arc(phi0, phi1, near_end):                     # tube boundary, counterclockwise, graded towards alpha_3
        if control == "arcs":
            return 0.0
        if near_end is None:
            q, w = _panels(24, np.linspace(phi0, phi1, 13))
        else:
            near, far = (phi0, phi1) if near_end == 0 else (phi1, phi0)
            d_near = max(min(abs(cen + radius * np.exp(1j * near) - a_3), radius), 1e-15)
            u, w = _graded(0.0, abs(far - near), d_near / radius, 40)
            q = near + np.sign(far - near) * u
        return np.sum(w * 1j * radius * np.exp(1j * q) * g(cen + radius * np.exp(1j * q)))

    d = a_3 - cen
    chord = cen + d / (2 * (1 - centre))
    total = 0.0 + 0.0j
    if chord - cen < radius:
        phi_c = np.arccos((chord - cen) / radius)
        v, w = _panels(24, np.linspace(-radius * np.sin(phi_c), radius * np.sin(phi_c), 13))
        total -= np.sum(w * 1j * g(chord + 1j * v))
        if d + r_al <= radius:
            case = "lips cross"
            total += arc(0.0, phi_c, 0) + arc(-phi_c, 0.0, 1) - lip(cen + radius, 1) + lip(cen + radius, -1)
        elif d - r_al < radius:
            case = "circle straddles"
            psi = np.arccos(np.clip((radius ** 2 - d ** 2 - r_al ** 2) / (2 * d * r_al), -1, 1))
            phi_q = np.angle(a_3 + r_al * np.exp(1j * psi) - cen)
            total += (-lip(a_3 + r_al, 1) + circ(0.0, psi) + arc(phi_q, phi_c, 0) + arc(-phi_c, -phi_q, 1)
                      + circ(2 * pi - psi, 2 * pi) + lip(a_3 + r_al, -1))
        else:
            case = "keyhole outside"
            total += -lip(a_3 + r_al, 1) + circ(0.0, 2 * pi) + lip(a_3 + r_al, -1) + arc(-phi_c, phi_c, None)
    else:
        case = "no chord"
        total += -lip(a_3 + r_al, 1) + circ(0.0, 2 * pi) + lip(a_3 + r_al, -1)
    ref = slice_integrals(f, T, beta, rho, theta, centre=centre, n=16)["real_line"]
    return {"joined": complex(total), "real_line": ref, "case": case, "s": d / radius}


def tube_join_survey(Ts=(1.7, 4.0), betas=(0.1, 0.5, 0.9), s_values=(0.3, 1.0, 1.2, 1.6), thetas=(0.3, 2.0),
                     exponent: float = 0.2) -> dict:
    """Lemma A‴: the joined fibre against the real line over a grid of base points next to the tube around (2,3)
    (radius 0.02, or (1 - beta) 0.02 for beta > 1/2), for the weights z^exponent and L^2 + pi^2, with the two
    controls. s = 1 puts R's circle across the tube boundary; s = 1.6 leaves H outside the tube."""
    weights = {"z^p": lambda L: np.exp(exponent * L), "L^2+pi^2": lambda L: L ** 2 + pi ** 2}
    rows = []
    for T in Ts:
        for beta in betas:
            radius = 0.02 if beta <= 0.5 else (1 - beta) * 0.02
            for s_target in s_values:
                rho = s_target * radius * beta * (1 - beta)
                for theta in thetas:
                    for name, f in weights.items():
                        out = tube_join(f, T, beta, rho, theta, "23", radius)
                        scale = max(1.0, abs(out["real_line"]))
                        miss = {k: abs(tube_join(f, T, beta, rho, theta, "23", radius, control=k)["joined"]
                                       - out["real_line"]) / scale for k in ("arcs", "lips")}
                        rows.append({"T": T, "beta": beta, "s": out["s"], "theta": theta, "weight": name,
                                     "case": out["case"], "error": abs(out["joined"] - out["real_line"]) / scale,
                                     "without_arcs": miss["arcs"], "lips_exchanged": miss["lips"]})
    return {"rows": rows, "largest_error": max(r["error"] for r in rows), "cases": sorted({r["case"] for r in rows})}


def other_piece_slice(f, T: float, beta: float, rho: float, theta: float, n: int = 16) -> dict:
    """Lemma O (GATE_6_GLOBAL section 7): a slice of the edge piece -T < beta < 0, computed directly, against the slice
    of the edge piece 0 < beta' < 1 of the relabelled square (x1, x2, x3, x4) -> (x2, x1, x4, x3), where T' = 1/T,
    beta' = -beta/T, L' = -L, alpha' = gamma - alpha, and t f(L)/prod x0i^2 = T^-2 t' f(-L')/prod y0i^2 (s = -1, t = -T;
    lengths in units s' = -1). The factor T^-2 is for alpha-line integrals at corresponding base points; with the
    measures of each labelling the piece itself carries T^eta.

    The direct side uses the invariants x0i^2 = a_i (alpha - alpha_i), a_1 = a_2 = -beta, a_3 = 1 - beta,
    a_4 = -(T + beta), each with -i0: the zeros of x01^2, x02^2, x03^2 lie above the real line, that of x04^2 below and
    to the left of them. The line is turned by 45 degrees about the middle of the gap, passing above alpha_4 and below
    the rest, and each logarithm is written with its cut pointing away from it. Returns both values, the relabelled
    base point and slice_integrals' loop H there (A''s loop, which represents the slice only where A'' applies)."""
    if not -T < beta < 0 or not rho > 0 or not T > 0:
        raise ValueError("need -T < beta < 0, rho > 0 and T > 0")
    c = 2 * np.sqrt(T * (1 + T))
    kappa = np.sqrt(rho) * np.cos(theta)
    a = np.array([-beta, -beta, 1 - beta, -(T + beta)])
    zeros = np.array([-1 - rho / beta, -rho / beta, rho / (1 - beta), (-T * (1 - beta) - rho + c * kappa) / (T + beta)])
    if not zeros[3] < zeros[:3].min():
        raise ValueError("the zero of x04^2 is not the leftmost")
    middle, h = 0.5 * (zeros[3] + zeros[:3].min()), 0.5 * (zeros[:3].min() - zeros[3])

    def integrand(alpha):
        logs = [np.log(a[i]) + np.log(zeros[i] - alpha) - 1j * pi for i in range(3)]
        logs.append(np.log(-a[3]) + np.log(alpha - zeros[3]) - 1j * pi)
        L = logs[1] + logs[3] - logs[0] - logs[2] - np.log(T)
        product = np.prod([a[i] * (alpha - zeros[i]) for i in range(4)], axis=0)
        return -T * f(L) / product

    v, wv = _panels(n, np.linspace(0.0, np.log(1e13 / h), 40))
    reach, jac = h * np.expm1(v), h * np.exp(v) * wv
    tilt = np.exp(-0.25j * pi)                    # above alpha_4 on the left, below the rest on the right
    direct = complex(tilt * (np.sum(jac * integrand(middle - reach * tilt)) + np.sum(jac * integrand(middle + reach * tilt))))

    T_r, beta_r = 1 / T, -beta / T
    gamma = beta - 1 + beta / T + c * kappa / T
    rho_r = (rho + beta + beta * gamma) / T
    kappa_r = (-rho / T + (1 - beta) * gamma / T + (T + beta) / T ** 2 + rho_r) / (2 * np.sqrt(T_r * (1 + T_r)))
    theta_r = float(np.arccos(np.clip(kappa_r / np.sqrt(rho_r), -1.0, 1.0)))
    out = slice_integrals(lambda L: f(-L), T_r, beta_r, rho_r, theta_r, n=n)
    return {"direct": direct, "relabelled": out["real_line"] / T ** 2, "loop": out["loop"] / T ** 2,
            "point": (T_r, beta_r, float(rho_r), theta_r), "transverse": float(rho_r - kappa_r ** 2)}


def _square_vectors(T, dps: int = 80):
    """Explicit Minkowski vectors of the square (x2 = 0, 2 p1.p2 = s = -1, x24^2 = t = -T) at dps digits."""
    import mpmath as mp
    mp.mp.dps = dps
    T = mp.mpf(T)
    e = [mp.matrix([1 if i == j else 0 for i in range(4)]) for j in range(4)]
    p1, p2 = (e[0] + e[3]) / 2, -(e[0] - e[3]) / 2
    xs = [-p1, 0 * e[0], p2, T * p1 - T * p2 + mp.sqrt(T * (T + 1)) * e[1]]
    return mp, p1, p2, e[1], e[2], xs


def chain_point_boundary(alpha, beta, rho, T: float = 1.7, theta=0.7, t=0.3, at_infinity: bool = False,
                         dps: int = 80) -> dict:
    """Boundary functions of Lemma C at a point of the lifted keyhole chain (Proposition W).

    x0 = alpha p1 + beta p2 + kappa e + nu n, kappa = sqrt(rho) cos theta, sigma = rho sin^2 theta, nu = sqrt(sigma) t,
    mu = sigma (1 - t^2), m = sqrt(mu) (Lemma P's segment). Returns the cones X.X_i, X^+ (T_inf) and m (Y), divided by
    alpha at infinity, and the local coordinates of P0: B = -(x0^2 - mu)/alpha and the transverse c, d, u = (kappa, nu,
    m)/alpha. Complex alpha, beta, rho are allowed."""
    mp, p1, p2, e1, e2, xs = _square_vectors(T, dps)
    md = lambda a, b: a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
    alpha, beta, rho = mp.mpmathify(alpha), mp.mpmathify(beta), mp.mpmathify(rho)
    kappa = mp.sqrt(rho) * mp.cos(theta)
    sigma = rho * mp.sin(theta) ** 2
    nu, mu = mp.sqrt(sigma) * t, sigma * (1 - t * t)
    x0 = alpha * p1 + beta * p2 + kappa * e1 + nu * e2
    norm = alpha if at_infinity else 1
    cones = [-(md(x0 - xi, x0 - xi) - mu) / 2 / norm for xi in xs]
    out = {"T1": cones[0], "T2": cones[1], "T3": cones[2], "T4": cones[3], "Tinf": 1 / norm, "Y": mp.sqrt(mu) / norm}
    out["B"] = -(md(x0, x0) - mu) / alpha
    out["transverse"] = [kappa / alpha, nu / alpha, mp.sqrt(mu) / alpha]
    return out


def boundary_orders(family, T: float = 1.7, at_infinity: bool = False, taus=(1e-6, 1e-8)) -> dict:
    """Orders of vanishing of the boundary functions along a family tau -> (alpha, beta, rho): slopes of log|f|
    between the two values of tau (Proposition W's inventory)."""
    import mpmath as mp
    vals = [chain_point_boundary(*family(mp.mpf(tau)), T=T, at_infinity=at_infinity) for tau in taus]
    d = mp.log(mp.mpf(taus[1])) - mp.log(mp.mpf(taus[0]))
    return {k: float((mp.log(abs(vals[1][k])) - mp.log(abs(vals[0][k]))) / d)
            for k in ("T1", "T2", "T3", "T4", "Tinf", "Y")}


# Proposition W's circle actions near the boundary, corrected (GATE_6_GLOBAL, after Proposition W), and Lemma V's
# test for torus terms of chains on which every holomorphic 5-form vanishes. Points are x = (alpha, beta, kappa, nu, m)
# with x_2 = 0, s = -1: u3 = (1 - beta) alpha - rho, B = beta + rho/alpha, rho = kappa^2 + nu^2 + m^2.

def boundary_action(name: str, theta, x):
    """One of the circle actions, as a map of x = (alpha, beta, kappa, nu, m) (mpmath or complex entries):
    'b'  m rotated at fixed (alpha, beta, kappa, nu)             (Proposition W as first written);
    'bt' m rotated at fixed (alpha, B, kappa, nu)                (the corrected action for Y);
    'c'  u3 = alpha (1 - B) rotated at fixed (alpha, kappa, nu, m) (T3; the same as Proposition W's d);
    'a'  w = 1/alpha rotated at fixed (B, kappa/alpha, nu/alpha, m/alpha) (T_inf);
    'E'  (B, kappa, nu, m) rotated with weights (2, 1, 1, 1) at fixed alpha (E12);
    'I'  every coordinate scaled by e^{i theta} (I)."""
    import mpmath as mp
    e = mp.expj(theta)
    a, beta, k, n, m = x
    rho = k * k + n * n + m * m
    B = beta + rho / a
    if name == "b":
        return [a, beta, k, n, e * m]
    if name == "bt":
        m2 = e * m
        return [a, B - (k * k + n * n + m2 * m2) / a, k, n, m2]
    if name == "c":
        return [a, 1 - e * (1 - B) - rho / a, k, n, m]
    if name == "a":
        a2 = a / e
        return [a2, B - rho / (e * a), k / e, n / e, m / e]
    if name == "E":
        return [a, e * e * beta, e * k, e * n, e * m]
    if name == "I":
        return [e * v for v in x]
    raise ValueError(name)


def sweep_normalised_determinant(psi, s, h=None) -> float:
    """|det| of the 5 x 5 complex Jacobian of a real 5-parameter sweep psi(s) -> C^5, divided by the product of its
    column norms (central differences at the working precision; 0 means the swept chain carries no holomorphic
    5-form there, Lemma J)."""
    import mpmath as mp
    h = h or mp.mpf(10) ** (-(mp.mp.dps // 2))
    cols = []
    for i in range(5):
        sp = list(s); sm = list(s)
        sp[i] += h; sm[i] -= h
        fp, fm = psi(sp), psi(sm)
        cols.append([(fp[r] - fm[r]) / (2 * h) for r in range(5)])
    norms = [mp.sqrt(sum(abs(c) ** 2 for c in col)) for col in cols]
    A = [[cols[i][r] / norms[i] if norms[i] else 0 for i in range(5)] for r in range(5)]
    det = mp.mpf(1)
    for j in range(5):                      # elimination with partial pivoting; an exactly singular matrix gives 0
        piv = max(range(j, 5), key=lambda r: abs(A[r][j]))
        if A[piv][j] == 0:
            return 0.0
        A[j], A[piv] = A[piv], A[j]
        det *= A[j][j]
        for r in range(j + 1, 5):
            f = A[r][j] / A[j][j]
            A[r] = [A[r][c] - f * A[j][c] for c in range(5)]
    return float(abs(det))


def face_weight(x, p: float, eta: float, T: float):
    """|G| = |z|^p |m|^(2 eta - 1) / |X1 X2 X3 X4| at x = (alpha, beta, kappa, nu, m), with the invariants of this
    section (x_2 = 0, s = -1): X1 = -((alpha+1) beta + rho), X2 = -(alpha beta + rho), X3 = (1-beta) alpha - rho,
    X4 = -(alpha-T)(beta+T) - (kappa-C)^2 - nu^2 - m^2, C = sqrt(T(T+1)), z = X2 X4 / (T X1 X3)."""
    import mpmath as mp
    a, beta, k, n, m = x
    rho = k * k + n * n + m * m
    C = mp.sqrt(T * (T + 1))
    X1, X2, X3 = -((a + 1) * beta + rho), -(a * beta + rho), (1 - beta) * a - rho
    X4 = -(a - T) * (beta + T) - (k - C) ** 2 - n * n - m * m
    z = X2 * X4 / (T * X1 * X3)
    return abs(z) ** p * abs(m) ** (2 * eta - 1) / abs(X1 * X2 * X3 * X4)


def sweep_density(psi, s, p: float, eta: float, T: float, h=None):
    """|G| |det J| for a real 5-parameter sweep psi(s) -> C^5 (central differences at the working precision): the
    density of a torus term's absolute integral W(eps) in the parameters s."""
    import mpmath as mp
    h = h or mp.mpf(10) ** (-(mp.mp.dps // 2))
    cols = []
    for i in range(5):
        sp = list(s); sm = list(s)
        sp[i] += h; sm[i] -= h
        fp, fm = psi(sp), psi(sm)
        cols.append([(fp[r] - fm[r]) / (2 * h) for r in range(5)])
    J = mp.matrix([[cols[i][r] for i in range(5)] for r in range(5)])
    return face_weight(psi(s), p, eta, T) * abs(mp.det(J))


def tube_functions_near_infinity(x, chi=1) -> dict:
    """Tube functions near I and P0 (Proposition W'), as moduli invariant under the actions of Y, T_inf, E12 and I.
    chi is the cut-off chi(|alpha|/eps^(3/2)) of the actions; B_chi = beta + chi rho/alpha. With
    N = max(|alpha|, ||(kappa, nu, m)||) and w = 1/alpha:
    'I'    N / (|alpha B_chi| + (1 - chi)(|kappa^2 + nu^2| + |m|^2)), finite where chi < 1 (only F0 reaches I);
    'Y_I'  |m| / N, Y's function near I;
    'inf'  h(|B_chi|) / |alpha|, h(b) = max(1, b/2)   (|1/alpha| = |1/B| |B/alpha| is not adapted near I);
    'E_P0' max(|B|^(1/2), |w| ||(kappa, nu, m)||), E12's weighted norm in the chart (w, B, kappa w, nu w, m w) at P0;
    'Y_P0' |m| |w| / E_P0, Y's strict transform there."""
    import mpmath as mp
    a, beta, k, n, m = x
    rho = k * k + n * n + m * m
    Bc = beta + chi * rho / a
    t = mp.sqrt(abs(k) ** 2 + abs(n) ** 2 + abs(m) ** 2)
    N = max(abs(a), t)
    NE = max(mp.sqrt(abs(Bc)), t / abs(a))
    return {"I": N / (abs(a * Bc) + (1 - chi) * (abs(k * k + n * n) + abs(m) ** 2)), "Y_I": abs(m) / N,
            "inf": max(1, abs(Bc) / 2) / abs(a), "E_P0": NE, "Y_P0": abs(m) / (abs(a) * NE)}


def im_L_ranges(T: float, points: int = 40, seed: int = 0, radius_fraction: float = 0.5, n: int = 801) -> dict:
    """Proposition F (GATE_6_GLOBAL): the largest |Im L|, L = log z, z = x02^2 x04^2/(x01^2 x03^2 T), on chains of the
    first edge piece (0 < beta < 1, s = -1, t = -T), at random real base points (beta, rho, theta):
    'line'    the real alpha line turned by 45 degrees about the gap, as in slice_integrals;
    'circle'  K's keyhole circle |alpha - alpha_3| = radius_fraction * D (D the distance to the nearest other zero);
    'lips'    the largest | |Im L| - pi | on the two lips of the real ray alpha > alpha_3 + r;
    'loop'    the loop H of slice_integrals (centres 0, 0.3, 0.45), at its points inside A''s tube |y| <= R_y = 0.05
              (base points with tube_bound(beta, R_y, T) < 1 only);
    'x3'      R''s keyhole next to x3 (b- and lambda-charts of Proposition R part 2, default fibre boxes, lip and
              circle, radial values on [0, 0.05] and on |radial| = 0.05, r0 = 0.01) on the physical branch
              L_chart - i pi, at the fibre values where the circle meets R''s quarter condition against the zero of
              x04^2 (|U_4| >= 4 r0 (1 + P), resp. |V_4| >= 4 r0 (1 + q)); elsewhere that zero can enter the circle
              (the default b-box at T = 0.6 reaches the tube around (3,4)). Lemma Q's whole admissible fibre at
              R_x = 0.1 reaches pi + 0.54 (internal review), more than these boxes;
    'x3_sign' the largest |zeta_chart/(-z) - 1| at real b-chart points: the charts' zeta is -z.
    Principal logarithms give the branch continued from the slice's real line."""
    if not T > 0 or not 0 < radius_fraction < 1:
        raise ValueError("need T > 0 and 0 < radius_fraction < 1")
    rng = np.random.default_rng(seed)
    c = 2 * np.sqrt(T * (1 + T))

    def L(alpha, beta, a_w, a_1, a_3, a_4):
        return (np.log(alpha - a_w) + np.log(alpha - a_4) + np.log(T + beta) - np.log(alpha - a_1)
                - np.log(a_3 - alpha) - np.log(1 - beta) - np.log(T))

    v = np.linspace(0.0, 1.0, n)
    phi = np.linspace(1e-9, 2 * pi - 1e-9, n)
    reach_t = np.geomspace(1.0, 1e12, n)
    out = {"line": 0.0, "circle": 0.0, "lips": 0.0, "loop": 0.0}
    done = 0
    while done < points:
        beta, rho, theta = rng.uniform(0.02, 0.98), 10 ** rng.uniform(-3, 2), rng.uniform(0, pi)
        kappa = np.sqrt(rho) * np.cos(theta)
        a_w, a_1, a_3 = -rho / beta, -1 - rho / beta, rho / (1 - beta)
        a_4 = (-T * (1 - beta) - rho + c * kappa) / (T + beta)
        near = max(a_w, a_4)
        if not near < a_3:
            continue
        done += 1
        args = (beta, a_w, a_1, a_3, a_4)
        middle, h = 0.5 * (near + a_3), 0.5 * (a_3 - near)
        reach = h * np.expm1(v * np.log(1e13 / h + 1))
        tilt = np.exp(-0.25j * pi)
        line = np.concatenate([middle - reach * tilt, middle + reach * tilt])
        out["line"] = max(out["line"], np.abs(L(line, *args).imag).max())
        r = radius_fraction * (a_3 - near)
        out["circle"] = max(out["circle"], np.abs(L(a_3 + r * np.exp(1j * phi), *args).imag).max())
        for sign in (1, -1):
            lip = a_3 + r * reach_t * (1 + sign * 1e-14j)
            out["lips"] = max(out["lips"], np.abs(np.abs(L(lip, *args).imag) - pi).max())
        ph = np.linspace(-pi * (1 - 1e-9), pi * (1 - 1e-9), n)
        if tube_bound(beta, 0.05, T) >= 1:
            continue
        for centre in (0.0, 0.3, 0.45):
            x = centre - (1 - centre) * np.exp(-1j * ph)
            y = rho / (beta * (1 - beta) * (1 - x))
            u4 = -T * (1 - beta) - y * (x + beta * (1 - x)) * (T + beta) - rho + c * kappa
            Lh = np.log(-1 / x) - np.log(1 - beta) - np.log1p(y) + np.log(u4 / (-T))
            inside = np.abs(y) <= 0.05
            if inside.any():
                out["loop"] = max(out["loop"], np.abs(Lh.imag[inside]).max())

    R, r0 = 0.05, 0.01
    radials = np.concatenate([np.linspace(1e-13 * R, R, 20), R * np.exp(2j * pi * np.arange(40) / 40)]).astype(complex)
    ring_phi = np.linspace(0, 2 * pi, 200)
    worst = 0.0
    for chart, (box, keep) in (("b", ((0.1, 0.25), 1.0)), ("lambda", ((0.2, 0.6), 2.0))):
        F = np.linspace(*box, 13)[:, None]
        radius = r0 * (1 + F)
        lipK = np.exp(np.log(radius) + (np.log(keep) - np.log(radius)) * np.linspace(0, 1, 100))
        K = np.concatenate([lipK.astype(complex), radius * np.exp(-1j * ring_phi)], axis=1)
        logK = np.concatenate([np.log(lipK).astype(complex), np.log(radius) - 1j * ring_phi], axis=1)
        for rad in radials:
            for C in np.cos(np.linspace(0, pi, 9)):
                if chart == "b":
                    b = rad
                    x02, x01 = -b * (1 - b) * (K + F), -(1 - b) * (1 + b * (K + F))
                    x04 = -b * (T + (K + (1 - b) * F) * (T + 1 - b) + b * (1 - b) * F - c * np.sqrt((1 - b) * F) * C)
                    A = -x02 * x04 / (x01 * b * b * T)
                    zero4 = -(T + b * (1 - b) * F - c * np.sqrt((1 - b) * F) * C) / (T + 1 - b) - (1 - b) * F
                else:
                    b = F * rad
                    x02, x01 = -rad * (1 - b) * (K + 1), -(1 - b) * (1 + rad * (K + 1))
                    x04 = -rad * (T * F + (K + 1 - b) * (T + 1 - b) + b * (1 - b) - c * np.sqrt(F * (1 - b)) * C)
                    A = -x02 * x04 / (x01 * F * rad * rad * T)
                    zero4 = -(T * F + b * (1 - b) - c * np.sqrt(F * (1 - b)) * C) / (T + 1 - b) - 1 + b
                quarter = (np.abs(zero4) >= 4 * radius)[:, 0]
                if quarter.any():
                    worst = max(worst, np.abs((np.log(A) - logK).imag[quarter] - pi).max())
    out["x3"] = worst
    sign = 0.0
    for _ in range(points):
        b, P, U, th = rng.uniform(0.005, 0.05), rng.uniform(0.1, 0.25), rng.uniform(0.01, 1.0), rng.uniform(0, pi)
        beta, rho = 1 - b, P * b * b * (1 - b)
        alpha = (U * b * b + rho) / b
        X1, X2, X3 = -((alpha + 1) * beta + rho), -(alpha * beta + rho), b * alpha - rho
        X4 = -alpha * (T + beta) - T * (1 - beta) - rho + c * np.sqrt(rho) * np.cos(th)
        x02, x01 = -b * (1 - b) * (U + P), -(1 - b) * (1 + b * (U + P))
        x04 = -b * (T + (U + (1 - b) * P) * (T + 1 - b) + b * (1 - b) * P - c * np.sqrt((1 - b) * P) * np.cos(th))
        sign = max(sign, abs((-x02 * x04 / (x01 * b * b * U * T)) / (-(X2 * X4 / (T * X1 * X3))) - 1))
    out["x3_sign"] = sign
    return {k: float(val) for k, val in out.items()}


def quarter_complex_c(b, P, theta, T: float):
    """Lemma M's base coordinate c continued to complex b (Lemma Q): the zero of x04^2 in U = u3/b^2 is -c(b),
    c(b) = (T+1)((w - k cos theta)^2 + k^2 sin^2 theta)/(T+1-b), w = sqrt((1-b)P), k = sqrt(T/(T+1))."""
    k = np.sqrt(T / (T + 1))
    w = np.sqrt((1 - np.asarray(b, dtype=complex)) * P)
    return (T + 1) * ((w - k * np.cos(theta)) ** 2 + k ** 2 * np.sin(theta) ** 2) / (T + 1 - b)


def quarter_complex_c_from_vectors(b: complex, P: float, theta: float, T: float, dps: int = 30) -> complex:
    """The same zero computed from explicit Minkowski vectors: x0 = alpha p1 + beta p2 + kappa e, beta = 1 - b,
    rho = beta P b^2, kappa = b sqrt(beta P) cos theta, alpha = b U + rho/b; (x0 - x4)^2 - mu is linear in U."""
    mp, p1, p2, e1, _, xs = _square_vectors(T, dps)
    md = lambda a, c: a[0] * c[0] - a[1] * c[1] - a[2] * c[2] - a[3] * c[3]
    b = mp.mpc(b)
    beta = 1 - b
    rho = beta * P * b ** 2
    kappa = b * mp.sqrt(beta * P) * mp.cos(theta)
    sigma = rho - kappa ** 2

    def f(U):
        x0 = (b * U + rho / b) * p1 + beta * p2 + kappa * e1
        d = x0 - xs[3]
        return md(d, d) - sigma
    f0, f1 = f(0), f(1)
    return complex(f0 / (f1 - f0))


def remaining_charts() -> dict:
    """Exact local forms in two charts of the keyhole chain outside the tube (sympy). All values True.

    E12: beta = m e, y = 1/e, x = q e (so m = beta y = -x02^2 and q = x y): the plane beta = 0 is
        e = 0 or m = 0; rho^eta d alpha d rho d beta/(x02^2 x01^2 x03^2) = m^(eta-1) times a
        function holomorphic at m = 0 and at e = 0, with a simple pole at q = 0 only.
    D3: alpha = l, 1 - beta = l b2, rho = l^2 r2, the dilation about x_3 with alpha as the scale:
        x02^2/l -> -1, x01^2 -> -1, x03^2 = l^2 (b2 - r2), the Jacobian is l^3, so the form is
        l^(2 eta - 1) times a function of (b2, r2) at l = 0.
    """
    import sympy as sp

    T, kappa = sp.symbols("T kappa", positive=True)
    c = 2 * sp.sqrt(T * (1 + T))
    zero = lambda e: sp.simplify(e) == 0
    m, e, q = sp.symbols("m e q", positive=True)
    beta, y, x = m * e, 1 / e, q * e
    alpha, rho = y * (x + beta * (1 - x)), beta * (1 - beta) * (1 - x) * y
    w = -alpha * beta - rho
    u1, u3 = w - beta, w + alpha
    u4 = -T * (1 - beta) - alpha * (T + beta) - rho + c * kappa
    jacobian = sp.Matrix([alpha, rho, beta]).jacobian([m, e, q]).det()
    out = {"E12: x02^2 = -m": zero(w + m), "E12: x01^2 = -m (1 + e)": zero(u1 + m * (1 + e)),
           "E12: x03^2 = q (1 - e m)": zero(u3 - q * (1 - e * m)),
           "E12: rho = m (1 - e m)(1 - e q)": zero(rho - m * (1 - e * m) * (1 - e * q)),
           "E12: jacobian/(x02^2 x01^2 x03^2) = 1/(m q (1 + e))": zero(jacobian / (w * u1 * u3) - 1 / (m * q * (1 + e))),
           "E12: x04^2 at m = 0 is -T (1 + q) + c kappa": zero(u4.subs(m, 0) + T * (1 + q) - c * kappa)}
    lam, b2, r2 = sp.symbols("lambda b2 r2", positive=True)
    alpha, beta, rho = lam, 1 - lam * b2, lam ** 2 * r2
    w = -alpha * beta - rho
    u1, u3 = w - beta, w + alpha
    u4 = -T * (1 - beta) - alpha * (T + beta) - rho + c * lam * kappa
    jacobian = sp.Matrix([alpha, rho, beta]).jacobian([lam, b2, r2]).det()
    out.update({"D3: x02^2/l = -1 at l = 0": zero(sp.limit(sp.simplify(w / lam), lam, 0) + 1),
                "D3: x01^2 = -1 at l = 0": zero(u1.subs(lam, 0) + 1),
                "D3: x03^2 = l^2 (b2 - r2)": zero(u3 - lam ** 2 * (b2 - r2)),
                "D3: x04^2/l = -(T + 1) - T b2 + c kappa at l = 0":
                    zero(sp.limit(sp.simplify(u4 / lam), lam, 0) + T + 1 + T * b2 - c * kappa),
                "D3: jacobian = l^3 up to sign": zero(jacobian ** 2 - lam ** 6)})
    return out


def _tube_density(corner: int, position: float, y, x, f, eta: float, T: float, n_theta: int = 24):
    """The reduced form at a fixed position along the edge, without the power y^(eta - 1) and
    without the factor that depends on the position only, averaged over the transverse angle.

    corner 0: the coordinates (beta, y, x) of Lemma T1, position = beta, full integrand:
        (1 + y)^(-1) (1 - x)^eta <f(L + log r)/r> / x,  L = log(-1/x) - log(1 - beta) - log(1 + y).
    corner 2: the coordinates (b, Y, x) of the edge (3,4), position = b = 1 - beta; here the
        factor ((T+1-b)/(T+1))^eta, which depends on the position only, is kept.
    """
    theta, w_theta = _transverse(eta, n_theta)
    if corner == 0:
        r = far_propagator_ratio(position, y[..., None], x[..., None], theta, T)
        L = np.log(-1 / x) - np.log(1 - position) - np.log1p(y)
        values = f(L[..., None] + np.log(r)) / r
        front = 1 / (1 + y)
    else:
        b = position
        c, k = 2 * np.sqrt(T * (1 + T)), np.sqrt(T / (T + 1)) * (1 if T > 0 else -1)   # T < -1: v* = -b k e
        P2 = ((T + 1 - b) * (1 - x) * y / (T + 1))[..., None]
        root = np.sqrt(P2) * np.cos(theta)
        rr = k * k + 2 * k * root + P2
        a = (-T - b * rr + c * (k + root)) / (T + 1 - b) + y[..., None]
        W = a * (1 - b) + b * rr
        u1 = -b * W - (1 - b)
        values = f(np.log(-1 / x)[..., None] + np.log(-W * (T + 1 - b) / (u1 * T))) * (-T / ((T + 1) * W * u1))
        front = ((T + 1 - b) / (T + 1)) ** eta
    return front * np.tensordot(values, w_theta, axes=([-1], [0])) * (1 - x) ** eta / x


def keyhole_tube(f, eta: float, T: float, position: float, radius: float, corner: int = 0,
                 centre: float = 0.3, n: int = 14, n_phi: int = 60) -> dict:
    """Proposition A2 of GATE_6_GLOBAL section 7: the keyhole chain in a tube around the edge.

    At a fixed position along the edge, and for rho below 2 beta (1 - beta) radius, the integral
    over real alpha is the integral over a loop H in x from 1 around 0 back to 1, with rho real
    ("two edges", then `slice_integrals`). Here H is the circle through x = 1 with the given
    centre, 0 <= centre < 1/2, run clockwise like the unit circle. Since rho is real, y lies on
    the ray of argument -arg(1 - x). Cut at |y| = radius and averaged over the transverse angle,
    that chain equals the product chain (0, radius) x unit circle plus a chain on |y| = radius:

        keyhole = product + arc.

    corner 0 uses the coordinates (beta, y, x), position = beta: the near corner for small beta,
    the middle of the edge, and the first far corner for beta near 1 (radius of order 1 - beta).
    corner 2 uses the coordinates (b, Y, x) of the edge (3,4), position = b = 1 - beta, 0 < b < 1:
    its corner at the cusp x_3 for small b. In the coordinates of corner 0 the factor that depends
    on the position only is left out of all three numbers.

    T < -1 is the timelike piece that works (s = -1, t = |T|, the edge (2,3); CUSP_LOCAL_MODEL
    section 14): the same with x04^2 of `far_propagator_ratio`, and at corner 2 the coordinates
    v* = -b k e, k = sqrt(|T|/(|T|-1)), |v - v*|^2 = b^2 (|T|-1+b)(1-x) Y/(|T|-1). There x_4 lies at
    beta = |T| > 1, so for 0 < b < 1 corner 2 lies on the prolongation of the edge (3,4) beyond x_3. `rho_imaginary` is the largest
    |Im rho|/|rho| on the nodes of the keyhole term; it is zero up to rounding.
    """
    if corner not in (0, 2):
        raise ValueError("corner is 0 (the coordinates beta, y, x) or 2 (the second far corner)")
    if not 0 < eta < 1 or not (T > 0 or T < -1) or not 0 <= centre < 0.5:
        raise ValueError("need 0 < eta < 1, T > 0 (or T < -1, timelike) and 0 <= centre < 1/2")
    if corner == 0 and (not 0 < position < 1 or not radius > 0 or tube_bound(position, radius, T) >= 1):
        raise ValueError("need 0 < beta < 1 and a radius for which the far propagator cannot vanish in the tube")
    if corner == 2 and (not 0 < position < 1 or not radius > 0 or tube_bound_far(position, radius, T) >= 1):
        raise ValueError("need 0 < b < 1 and a radius for which x02^2/b and x01^2 cannot vanish in the tube")
    v, wv = _legendre(n_phi, 0.0, 1.0)
    phi = np.concatenate([-pi * (1 - v ** 6), pi * (1 - v ** 6)])
    w_phi = np.concatenate([6 * pi * v ** 5 * wv] * 2)
    loop = lambda c0: (c0 - (1 - c0) * np.exp(-1j * phi), w_phi * 1j * (1 - c0) * np.exp(-1j * phi))
    x_h, w_h = loop(centre)
    x_c, w_c = loop(0.0)
    lam, w_lam = _segment(radius, eta, n)
    chi = np.angle(1 - x_h)
    density = lambda yy, xx: _tube_density(corner, position, yy, xx[:, None] + 0 * yy, f, eta, T)
    rays = lam[None, :] * np.exp(-1j * chi)[:, None]
    keyhole = np.einsum("i,j,ij->", w_h * np.exp(-1j * eta * chi), w_lam, density(rays, x_h))
    product = np.einsum("i,j,ij->", w_c, w_lam, density(lam[None, :] + 0j * x_c[:, None], x_c))
    u, wu = _legendre(24, 0.0, 1.0)
    tau = -chi[:, None] * u[None, :]
    on_arc = radius * np.exp(1j * tau)
    weights = w_h[:, None] * (-chi[:, None] * wu[None, :]) * 1j * radius ** eta * np.exp(1j * eta * tau)
    arc = np.sum(weights * density(on_arc, x_h))
    real = ((1 - x_h)[:, None] * rays)[:, 1:]                           # rho up to a positive factor
    return {"eta": eta, "T": T, "corner": corner, "position": position, "radius": radius,
            "keyhole": complex(keyhole), "product": complex(product), "arc": complex(arc),
            "defect": float(abs(keyhole - product - arc)),
            "rho_imaginary": float(np.max(np.abs(real.imag) / np.abs(real)))}


def edge_piece_against_corners(p: complex, eta: float, T: float, R: float = 0.05,
                               one_dimensional: bool = False, n: int | None = None) -> dict:
    """An edge piece of the full integral against the three local compact chains.

    A(p; T) of `cusp_local.edge_piece` (prefactor s t, measure d alpha d beta d^(2+2 eta) y) minus
    kappa [ P_near/(e-1)^2 + (P_far1 + P_far2)/((e^2-1)(e-1)) ],  e = exp(2 pi i eta),
    kappa = -pi^(1+eta)/Gamma(1+eta). If the three corners carry the whole double pole with these
    coefficients, eta times the difference stays bounded as eta -> 0. Its limit depends on R.
    With `one_dimensional` the edge piece is taken from `cusp_local.edge_piece_one_dim`, which is
    fast, stays accurate at small eta and accepts complex p. `n` sets the radial rules of the corners
    (default: those of `full_near_end` and `far_end_corner`); the cost grows like n^2.
    """
    from scipy.special import gamma

    from . import cusp_local as cl

    f = lambda L: np.exp(p * L)
    kappa = -pi ** (1 + eta) / gamma(1 + eta)
    rule = {} if n is None else {"n": n}
    near = full_near_end(f, eta, R, T, **rule)["torus_over_factor_squared"]
    far = [far_end_corner(f, eta, T, corner, **rule)["torus_over_factors"] for corner in (1, 2)]
    local = kappa * (near + far[0] + far[1])
    whole = complex(cl.edge_piece_one_dim(p, eta, T / (T + 1))) if one_dimensional else complex(cl.edge_piece(p, eta, T))
    return {"p": p, "eta": eta, "T": T, "R": R, "edge_piece": whole, "corners": local, "near": kappa * near,
            "far": [kappa * far[0], kappa * far[1]], "remainder": whole - local,
            "eta_times_remainder": eta * (whole - local), "eta_squared_times_edge_piece": eta ** 2 * whole}


def chart_dictionary(region: str = "--", angle: float = 1.1, points: int = 120, seed: int = 0) -> dict:
    """The weighted chart (a, b, c, d) of GATE_6_CLOSURE against the resolved coordinates.

    Exact: a x04^2/x01^2, d x04^2/x03^2 and (ad - bc) x04^2/x02^2 are constants, and
    bc/(ad) = 1 + z. The first constant squared is t/s; the second is minus the first and the
    third is 1 up to a common sign that depends on the normalisation of the spinors (it changes
    with `angle`). On the exceptional divisor y = 0: a is a Moebius function of beta, proportional
    to beta/(1 - beta), and z = -1/x. Returns the constants and the largest deviations found.
    """
    from . import lorentzian_cusp as lc
    from . import lorentzian_edges as le

    Z, X = lc.real_square_twistors(region, angle)
    p1, p2 = X[1] - X[0], X[2] - X[1]
    s, t = le.msq(p1 + p2), le.msq(X[3] - X[1])
    e1, e2 = le._transverse_basis(p1, p2)
    dot = lambda u, v: u[0] * v[0] - u[1] * v[1] - u[2] * v[2] - u[3] * v[3]

    def point(alpha, beta, rho, theta):
        return X[1] + alpha * p1 + beta * p2 + np.sqrt(rho) * (np.cos(theta) * e1 + np.sin(theta) * e2)

    rng = np.random.default_rng(seed)
    rows = []
    for _ in range(points):
        x0 = point(rng.normal(), rng.normal(), abs(rng.normal()), rng.uniform(0, 2 * pi))
        a, b, c, d = lc.chart_of_real_point(x0, Z)
        I = [dot(x0 - xi, x0 - xi) for xi in X]
        rows.append([a * I[3] / I[0], d * I[3] / I[2], (a * d - b * c) * I[3] / I[1],
                     b * c / (a * d) - 1 - I[1] * I[3] * s / (I[0] * I[2] * t)])
    rows = np.array(rows)
    k_a = rows[:, 0].mean()
    on_divisor = {}
    for size in (1e-4, 1e-6, 1e-8):
        worst = 0.0
        for _ in range(30):
            beta = 0.2 * np.exp(2j * pi * rng.uniform())
            x = -np.exp(-1j * rng.uniform(-3, 3))
            y = size * np.exp(2j * pi * rng.uniform())
            x0 = point(y * (x + beta * (1 - x)), beta, abs(s) * beta * (1 - beta) * (1 - x) * y + 0j, rng.uniform(0, 2 * pi))
            a, b, c, d = lc.chart_of_real_point(x0, Z)
            I = [dot(x0 - xi, x0 - xi) for xi in X]
            z = I[1] * I[3] * s / (I[0] * I[2] * t)
            worst = max(worst, abs(a * t * (1 - beta) / (-k_a * abs(s) * beta) - 1), abs(z * x + 1))
        on_divisor[size] = worst
    return {"constant_spread": [float(np.abs(rows[:, k] - rows[:, k].mean()).max()) for k in range(3)],
            "constants": [complex(rows[:, k].mean()) for k in range(3)], "s": float(s), "t": float(t),
            "cross_ratio_identity": float(np.abs(rows[:, 3]).max()), "on_divisor": on_divisor}


def _far_corner_geometry(corner: int, region: str, angle: float):
    """The square, T = t/s, the twistor order of the weighted chart at x_3, and the point of the corner chain of
    Proposition T-double-prime at (b, Y, x, q), for corner 1 (the edge (2,3)) or corner 2 (the edge (3,4))."""
    from . import lorentzian_cusp as lc
    from . import lorentzian_edges as le

    Z, X = lc.real_square_twistors(region, angle)
    p1, p2 = X[1] - X[0], X[2] - X[1]
    s, t = le.msq(p1 + p2), le.msq(X[3] - X[1])
    T = t / s
    e1, e2 = le._transverse_basis(p1, p2)
    dot = lambda u, v: u[0] * v[0] - u[1] * v[1] - u[2] * v[2] - u[3] * v[3]
    th = np.linspace(0, 2 * pi, 3601)
    a_star = th[int(np.argmax([dot(np.cos(q) * e1 + np.sin(q) * e2, X[1] - X[3]) for q in th]))]
    e = np.cos(a_star) * e1 + np.sin(a_star) * e2           # far-edge transverse direction (c kappa > 0)
    ep = -np.sin(a_star) * e1 + np.cos(a_star) * e2
    c = 2 * np.sqrt(T * (1 + T))

    def root(alpha, beta, ve, vp):
        return X[1] + alpha * p1 + beta * p2 + np.sqrt(abs(s)) * (ve * e + vp * ep)

    def point(b, Y, x, q):
        if corner == 2:
            k = np.sqrt(T / (T + 1))
            P2 = (T + 1 - b) * (1 - x) * Y / (T + 1)
            ve, vp = b * (k + np.sqrt(P2) * np.cos(q)), b * np.sqrt(P2) * np.sin(q)
            a = (-T - (ve ** 2 + vp ** 2) / b + c * ve / b) / (T + 1 - b) + Y
            return root(b * a, 1 - b, ve, vp)
        A, P = Y * (1 - b * (1 - x)), (1 - b) * (1 - x) * Y
        r = b * np.sqrt(P)
        return root(b * A, 1 - b, r * np.cos(q), r * np.sin(q))

    order = [1, 2, 3, 0] if corner == 2 else [2, 1, 0, 3]
    return Z[order], s, t, T, point


def far_end_chart_dictionary(corner: int, sizes=(1e-4, 1e-6), points: int = 40, seed: int = 0,
                             region: str = "--", angle: float = 1.1) -> dict:
    """The far-end corner tori of Proposition T-double-prime (GATE_6_GLOBAL section 7) in the weighted chart at the next
    cusp x_3 (Proposition T-quadruple-prime). Corner 2 (the edge (3,4)) in the chart of the twistors (Z2, Z3, Z4, Z1),
    corner 1 (the edge (2,3)) in that of (Z3, Z2, Z1, Z4). To leading order in b and Y:
        corner 2: a = sqrt(s/t) T/(T+1) b,  d = sqrt(t/s) (T+1)/T b Y,  z = -x;
        corner 1: a = sqrt(t/s) b,          d = sqrt(s/t) b Y,          z = -x,
    with T = t/s. Returns, per size of |b| = |Y|, the largest relative deviations from these on random points of the
    torus; they decrease like the square root of the size (float64 limits sizes below about 1e-7)."""
    from . import lorentzian_cusp as lc

    Zc, s, t, T, point = _far_corner_geometry(corner, region, angle)
    ka, kd = ((np.sqrt(s / t) * T / (T + 1), np.sqrt(t / s) * (T + 1) / T) if corner == 2
              else (np.sqrt(t / s), np.sqrt(s / t)))
    rng = np.random.default_rng(seed)
    out = {}
    for size in sizes:
        dev = [0.0, 0.0, 0.0]
        for _ in range(points):
            b = size * np.exp(2j * pi * rng.uniform())
            Y = size * np.exp(2j * pi * rng.uniform())
            x = -np.exp(-1j * rng.uniform(-3, 3))
            a, bb, cc, d = lc.chart_of_real_point(point(b, Y, x, rng.uniform(0, 2 * pi)), Zc)
            z = bb * cc / (a * d) - 1
            dev = [max(dev[0], abs(a / (b * ka) - 1)), max(dev[1], abs(d / (b * Y * kd) - 1)),
                   max(dev[2], abs(z / x + 1))]
        out[size] = {"a": dev[0], "d": dev[1], "z": dev[2]}
    return {"T": float(T), "deviations": out}


def edge_divisor_chart_check(Y_sizes=(1e-8, 1e-10), b_sizes=(0.1, 0.25), points: int = 30, seed: int = 7,
                             region: str = "--", angle: float = 1.1) -> dict:
    """Lemma T3, part 1 (GATE_6_GLOBAL section 7): on the edge divisor Y = 0 the weighted chart at x_3 is exact, not
    only to leading order. Corner 1: a (1-b)/b -> +-sqrt(T); corner 2: a (T+1-b)/b -> +-sqrt(T); both: chart z = -x,
    with T = t/s. (The near end is `chart_dictionary`, on_divisor.) From the twistor chart, on random points of the
    corner chain with |Y| and |b| as given. Returns per corner and per (|Y|, |b|): the relative spread of a times the
    Moebius factor over b, |mean^2/T - 1|, the largest |z/x + 1|, and the spread of the linear form of
    Proposition T-quadruple-prime (the control, which should be of order |b|). The first three fall like sqrt|Y|."""
    from . import lorentzian_cusp as lc

    rng = np.random.default_rng(seed)
    out = {}
    for corner in (1, 2):
        Zc, s, t, T, point = _far_corner_geometry(corner, region, angle)
        mob = (lambda b: b / (1 - b)) if corner == 1 else (lambda b: b / (T + 1 - b))
        lin = (lambda b: b) if corner == 1 else (lambda b: b / (T + 1))
        rows = {}
        for Ysize in Y_sizes:
            for bsize in b_sizes:
                ks, kl, dz = [], [], []
                for _ in range(points):
                    b = bsize * np.exp(2j * pi * rng.uniform())
                    Y = Ysize * np.exp(2j * pi * rng.uniform())
                    x = -np.exp(-1j * rng.uniform(-3, 3))
                    a, bb, cc, d = lc.chart_of_real_point(point(b, Y, x, rng.uniform(0, 2 * pi)), Zc)
                    ks.append(a / mob(b))
                    kl.append(a / lin(b))
                    dz.append(abs((bb * cc / (a * d) - 1) / x + 1))
                ks, kl = np.array(ks), np.array(kl)
                m = ks.mean()
                rows[(Ysize, bsize)] = {"spread": float(np.max(np.abs(ks / m - 1))),
                                        "square": float(abs(m ** 2 / T - 1)), "z": float(max(dz)),
                                        "linear_spread": float(np.max(np.abs(kl / kl.mean() - 1)))}
        out[corner] = rows
    return {"T": float(T), "corners": out}


def torus_degrees(n: int = 16, R: float = 0.02, region: str = "--", angle: float = 1.1) -> dict:
    """Orientation bookkeeping (GATE_6_GLOBAL, after Proposition T-quadruple-prime): the degree of each compact
    torus onto the tube over the geometric cycle in its weighted chart, as the integral of
    (2 pi i)^-3 dlog a ^ dlog z ^ dlog d over |beta| (or |b|) = R, |y| (or |Y|) = R, x on the unit circle. The
    transverse direction is taken orthogonal to the far edge, where the invariants depend on rho only and the
    maps are single-valued; a, z, d are the exact invariant ratios of Propositions T-triple-prime and
    T-quadruple-prime. The tori are oriented with b, beta, y, Y counterclockwise and x clockwise, in each chart's own
    convention. Expected: -1 at the near end, +1 at both far-end corners. As parts of the Lorentzian chain (beta
    increasing) the far tori enter with b clockwise, so all three are -1 there; the degree alone is chart-dependent
    (the two charts at x3 differ by (a,b,c,d) -> (d,c,b,a)), only degree times residue sign is not."""
    from . import lorentzian_cusp as lc
    from . import lorentzian_edges as le

    Z, X = lc.real_square_twistors(region, angle)
    p1, p2 = X[1] - X[0], X[2] - X[1]
    s, t = le.msq(p1 + p2), le.msq(X[3] - X[1])
    e1, e2 = le._transverse_basis(p1, p2)
    T = t / s
    dot = lambda u, v: u[0] * v[0] - u[1] * v[1] - u[2] * v[2] - u[3] * v[3]
    _th = np.linspace(0, 2 * np.pi, 3601)
    _as = _th[int(np.argmax([dot(np.cos(q) * e1 + np.sin(q) * e2, X[1] - X[3]) for q in _th]))]
    E_ = np.cos(_as) * e1 + np.sin(_as) * e2          # far-edge transverse direction
    EP = -np.sin(_as) * e1 + np.cos(_as) * e2         # orthogonal to it: kappa = 0 along EP


    def inv(x0):
        return [dot(x0 - X[i], x0 - X[i]) for i in range(4)]


    def near(beta, y, x):
        alpha = y * (x + beta * (1 - x))
        rho = abs(s) * beta * (1 - beta) * (1 - x) * y
        # transverse vector sqrt(rho) EP enters the invariants only through rho (EP . p1 = EP . p2 = 0, EP . E_ = 0)
        I = inv(X[1] + alpha * p1 + beta * p2)
        I = [Ii - rho for Ii in I]                     # (x0 - X_i)^2 = (base - X_i)^2 + (sqrt(rho) EP)^2 = ... - rho
        I01, I02, I03, I04 = I
        return np.array([I01 / I04, I02 * I04 * s / (I01 * I03 * t), I03 / I04])


    def corner(c):
        k = np.sqrt(T / (T + 1))
        C2 = 2 * np.sqrt(T * (1 + T))

        def f(b, Y, x):
            if c == 2:
                P2 = (T + 1 - b) * (1 - x) * Y / (T + 1)
                ve, vp2 = b * k, b * b * P2                       # q = pi/2: v = b k E_ + b sqrt(P2) EP
                a_ = (-T - (ve ** 2 + vp2) / b + C2 * ve / b) / (T + 1 - b) + Y
                base = X[1] + b * a_ * p1 + (1 - b) * p2 + np.sqrt(abs(s)) * ve * E_
                I = [Ii - abs(s) * vp2 for Ii in inv(base)]
                I01, I02, I03, I04 = I
                return np.array([I02 / I01, I03 * I01 / (I02 * I04), I04 / I01])
            A, P = Y * (1 - b * (1 - x)), (1 - b) * (1 - x) * Y
            rho_n = b * b * P                                      # q = pi/2: transverse along EP, kappa = 0
            base = X[1] + b * A * p1 + (1 - b) * p2
            I = [Ii - abs(s) * rho_n for Ii in inv(base)]
            I01, I02, I03, I04 = I
            return np.array([I04 / I01, I03 * I01 / (I04 * I02), I02 / I01])
        return f


    def degree(fun, R1, R2, n, h=1e-6):
        ph = 2 * np.pi * np.arange(n) / n
        tot = 0j
        for p_ in ph:
            for q_ in ph:
                for r_ in ph:
                    pt = lambda dp, dq, dr: fun(R1 * np.exp(1j * (p_ + dp)), R2 * np.exp(1j * (q_ + dq)), -np.exp(-1j * (r_ + dr)))
                    f0 = pt(0, 0, 0)
                    J = [(pt(h, 0, 0) - pt(-h, 0, 0)) / (2 * h) / f0, (pt(0, h, 0) - pt(0, -h, 0)) / (2 * h) / f0,
                         (pt(0, 0, h) - pt(0, 0, -h)) / (2 * h) / f0]
                    tot += np.linalg.det(np.array(J).T)
        return tot * (2 * np.pi / n) ** 3 / (2j * np.pi) ** 3

    return {"near": degree(near, R, R, n), "far corner 2": degree(corner(2), R, R, n),
            "far corner 1": degree(corner(1), R, R, n)}


def example36_orientation(n: int = 10, R: float = 0.02, region: str = "--", angle: float = 1.1) -> dict:
    """The sign of the Lorentzian near-end compact chain relative to example 36's oriented tube (GATE_6_GLOBAL,
    section 7, "The sign relative to example 36"). A statement about classes in H_4(U; Z), at eta = 0, for
    single-valued F.

    Both are 4-cycles in the complement of {a d (ad - bc) = 0} in the chart (Z1, Z2, Z3, Z4), whose fourth homology
    is Z (the complement is (C*)^2 times C^2 minus a smooth conic). So one closed form decides the relation: the
    twistor form w = da db dc dd / (a d (ad - bc)), F = 1.
      - example36: the period of w over the tube over the capped cycle of examples/weighted_boundary_cycle.py,
        b = r u, c = r v, d = r^2, orientation (arg a, arg z, theta in [0, pi]) with r last, over (2 pi i)^4.
      - lorentzian: the period of w over the near-end compact torus (beta, y counterclockwise, x clockwise, in that
        order; Lemma T1) times the real transverse circle (last), over (2 pi i)^4. Evaluated as
        G(x0) d^4x0 with d^4x0 = J0 (1/2) D3 dbeta dy dx dth; the full sum over th makes the branch of sqrt(rho)
        irrelevant (n even).
      - orientation_of_real_chain: sign det d x0 / d(alpha, rho, beta, th) = sign(-J0), J0 = det[p1, p2, e1, e2]:
        the standard orientation of R^4 against the order (alpha, rho, beta) of Omega_eta, th last.
      - eps = orientation_of_real_chain * round(lorentzian).
      - chart_ratios: w in the charts at the other cusps (cyclic and reflected) over w in (Z1, Z2, Z3, Z4), as forms
        on position space, at six random complex points (first value and spread)."""
    import itertools
    from . import lorentzian_cusp as lc
    from . import lorentzian_edges as le

    Z, X = lc.real_square_twistors(region, angle)
    p1, p2 = X[1] - X[0], X[2] - X[1]
    if le.msq(p1 + p2) >= 0:
        raise ValueError("Lemma T1 needs s < 0 at x2")
    s_abs = abs(le.msq(p1 + p2))
    e1, e2 = le._transverse_basis(p1, p2)
    J0 = float(np.linalg.det(np.array([p1, p2, e1, e2]).T).real)
    norm = (2j * np.pi) ** 4

    def chart(x0, order):
        return np.array(lc.chart_of_real_point(x0, Z[list(order)]))

    def G(x0, order=(0, 1, 2, 3), h=1e-5):
        J = np.empty((4, 4), complex)
        for m in range(4):
            dx = np.zeros(4)
            dx[m] = h
            J[:, m] = (chart(x0 + dx, order) - chart(x0 - dx, order)) / (2 * h)
        a, b, c, d = chart(x0, order)
        return np.linalg.det(J) / (a * d * (a * d - b * c))

    ang = 2 * np.pi * np.arange(n) / n
    half = 2 * np.pi * (np.arange(n) + 0.5) / n
    tot = 0j
    for psi, chi, xi in itertools.product(ang, ang, half):
        beta, y, x = R * np.exp(1j * psi), R * np.exp(1j * chi), -np.exp(-1j * xi)
        alpha = y * (x + beta * (1 - x))
        rho = s_abs * beta * (1 - beta) * (1 - x) * y
        D3 = np.linalg.det(np.array([
            [y * (1 - x), x + beta * (1 - x), y * (1 - beta)],
            [1, 0, 0],
            [s_abs * (1 - 2 * beta) * (1 - x) * y, s_abs * beta * (1 - beta) * (1 - x), -s_abs * beta * (1 - beta) * y]]))
        sq = np.sqrt(rho)
        g = sum(G(X[1] + alpha * p1 + beta * p2 + sq * (np.cos(t) * e1 + np.sin(t) * e2)) for t in ang)
        tot += g * J0 * 0.5 * D3 * (1j * beta) * (1j * y) * (1j * np.exp(-1j * xi))
    lorentzian = tot * (2 * np.pi / n) ** 4 / norm

    def tube_point(q, Ra=0.3, Rr=0.2):
        a, z, r = Ra * np.exp(1j * q[0]), np.exp(1j * q[1]), Rr * np.exp(1j * q[3])
        u = np.sqrt(abs(a * (z + 1))) * np.exp(1j * q[2])
        return np.array([a, r * u, r * a * (z + 1) / u, r * r])

    tot = 0j
    for q in itertools.product(ang, half, np.pi * (np.arange(n) + 0.5) / n, ang):
        q = np.array(q)
        J = np.empty((4, 4), complex)
        for m in range(4):
            dq = np.zeros(4)
            dq[m] = 1e-6
            J[:, m] = (tube_point(q + dq) - tube_point(q - dq)) / 2e-6
        a, b, c, d = tube_point(q)
        tot += np.linalg.det(J) / (a * d * (a * d - b * c))
    example36 = tot * (2 * np.pi / n) ** 3 * (np.pi / n) / norm

    rng = np.random.default_rng(7)
    pts = [X[1] + 0.3 * (rng.normal(size=4) + 1j * rng.normal(size=4)) for _ in range(6)]
    base = np.array([G(q) for q in pts])
    ratios = {}
    for name, order in (("x3 cyclic", (1, 2, 3, 0)), ("x3 reflected", (2, 1, 0, 3)),
                        ("x4 cyclic", (2, 3, 0, 1)), ("x1 cyclic", (3, 0, 1, 2))):
        r = np.array([G(q, order) for q in pts]) / base
        ratios[name] = (complex(r[0]), float(np.max(np.abs(r - r[0]))))
    if abs(lorentzian - round(lorentzian.real)) > 1e-6:
        raise RuntimeError("period not an integer: torus radius too large or n too small")
    sign = float(np.sign(-J0))
    return {"example36": complex(example36), "lorentzian": complex(lorentzian), "orientation_of_real_chain": sign,
            "eps": sign * round(lorentzian.real), "chart_ratios": ratios}


def near_end_lifted_periods(ps=(0.3, -0.4, 0.25 + 0.3j, 0.7, -0.85), n: int = 8, nxi: int = 16, R: float = 0.02,
                            region: str = "--", angle: float = 1.1, general=None) -> dict:
    """Weights with branches at eta = 0 (GATE_6_GLOBAL section 7, "Weights with branches").

    On the cover of U where L = log z is single-valued, restricted to a contractible neighbourhood N of the segment
    {Re L = 0, |Im L| <= pi}, the class of the lifted tube over example 36's capped cycle generates H_4 = Z. The
    near-end compact chain, with L continued along it (L = i xi + Log(z e^{-i xi}), x = -e^{-i xi}, xi in (-pi, pi)),
    lifts to a closed chain there: the transverse circle collapses at x = 1, the two ends of the x-loop. So one period
    fixes it, and every weight F holomorphic on N has the same period over both chains, (2 pi i)^4 M[F].

    Returns, for F = z^p (each p) and the weights log^2 z + pi^2 and log^4 z: the period over the near-end chain and over
    example 36's lifted tube divided by (2 pi i)^4 M[F]; and the range of L on the chain (max |Re L|, max |Im L| - pi),
    which must lie in N. Gauss-Legendre in xi (the cut at the cap), trapezoid rule in the other angles.

    `general` maps names to weights f(L, I), I the four x0i^2 at the node: their periods over the near-end chain,
    divided by (2 pi i)^4 (not by M), are returned under "general" (used for forms that are not functions of z alone,
    GATE_6_PROOF, "The Baikov frame", part 8)."""
    import itertools
    from . import lorentzian_cusp as lc
    from . import lorentzian_edges as le

    Z, X = lc.real_square_twistors(region, angle)
    p1, p2 = X[1] - X[0], X[2] - X[1]
    s, t = le.msq(p1 + p2), le.msq(X[3] - X[1])
    if s >= 0:
        raise ValueError("the near-end chain of Lemma T1 needs s < 0 at x2")
    e1, e2 = le._transverse_basis(p1, p2)
    J0 = float(np.linalg.det(np.array([p1, p2, e1, e2]).T).real)
    norm = (2j * np.pi) ** 4
    dot = lambda u, v: u[0] * v[0] - u[1] * v[1] - u[2] * v[2] - u[3] * v[3]
    weights = {f"z^{p}": (lambda L, p=p: np.exp(p * L), np.sin(np.pi * p) / (np.pi * p)) for p in ps}
    weights["log^2 z + pi^2"] = (lambda L: L * L + np.pi ** 2, 2 * np.pi ** 2 / 3)
    weights["log^4 z"] = (lambda L: L ** 4, np.pi ** 4 / 5)

    def chart(x0):
        return np.array(lc.chart_of_real_point(x0, Z))

    def G(x0, h=1e-5):
        J = np.empty((4, 4), complex)
        for m in range(4):
            dx = np.zeros(4)
            dx[m] = h
            J[:, m] = (chart(x0 + dx) - chart(x0 - dx)) / (2 * h)
        a, b, c, d = chart(x0)
        return np.linalg.det(J) / (a * d * (a * d - b * c))

    ang = 2 * np.pi * np.arange(n) / n
    gx, gw = np.polynomial.legendre.leggauss(nxi)
    lor = {k: 0j for k in weights}
    gen = {k: 0j for k in (general or {})}
    re_max, im_excess = 0.0, -np.inf
    for (psi, chi), (xi, wx) in itertools.product(itertools.product(ang, ang), zip(np.pi * gx, np.pi * gw)):
        beta, y, x = R * np.exp(1j * psi), R * np.exp(1j * chi), -np.exp(-1j * xi)
        alpha = y * (x + beta * (1 - x))
        rho = abs(s) * beta * (1 - beta) * (1 - x) * y
        D3 = np.linalg.det(np.array([
            [y * (1 - x), x + beta * (1 - x), y * (1 - beta)], [1, 0, 0],
            [abs(s) * (1 - 2 * beta) * (1 - x) * y, abs(s) * beta * (1 - beta) * (1 - x), -abs(s) * beta * (1 - beta) * y]]))
        sq = np.sqrt(rho)
        jac = J0 * 0.5 * D3 * (1j * beta) * (1j * y) * (1j * np.exp(-1j * xi)) * wx * (2 * np.pi / n) ** 3
        for th in ang:
            x0 = X[1] + alpha * p1 + beta * p2 + sq * (np.cos(th) * e1 + np.sin(th) * e2)
            I = [dot(x0 - X[i], x0 - X[i]) for i in range(4)]
            L = 1j * xi + np.log(I[1] * I[3] * s / (I[0] * I[2] * t) * np.exp(-1j * xi))
            re_max, im_excess = max(re_max, abs(L.real)), max(im_excess, abs(L.imag) - np.pi)
            g = G(x0) * jac
            for k, (f, _) in weights.items():
                lor[k] += g * f(L)
            for k, f in (general or {}).items():
                gen[k] += g * f(L, I)
    sign = float(np.sign(-J0))
    tube = {k: 0j for k in weights}
    for phi, wp in zip(np.pi * gx, np.pi * gw):        # the lifted tube: w pulls back to 2 dpsi dphi dtheta domega
        for k, (f, _) in weights.items():
            tube[k] += 2 * (1j) ** 4 * f(1j * phi) * wp * (2 * np.pi) ** 2 * np.pi
    return {"lorentzian": {k: complex(sign * lor[k] / (norm * m)) for k, (_, m) in weights.items()},
            "example36": {k: complex(tube[k] / (norm * m)) for k, (_, m) in weights.items()},
            "general": {k: complex(sign * v / norm) for k, v in gen.items()},
            "max_abs_re_L": float(re_max), "max_im_L_minus_pi": float(im_excess)}


def far_end_lifted_periods(corner: int, ps=(0.3, -0.4, 0.25 + 0.3j, 0.7, -0.85), n: int = 8, nxi: int = 16,
                           R_b: float = 0.002, R_Y: float = 0.0008, region: str = "--", angle: float = 1.1,
                           general=None) -> dict:
    """Weights with branches at the far end (GATE_6_GLOBAL section 7, "Weights with branches"): the far-end corner torus
    `corner` (1: the edge (2,3); 2: the edge (3,4); both at the cusp x3, Proposition T-double-prime) against the lifted
    tube, on the cover where L = log z is single-valued.

    The torus: b = R_b e^{i psi}, Y = R_Y e^{i chi} counterclockwise, x = -e^{-i xi} clockwise, the transverse angle q
    last; as a part of the Lorentzian chain it carries the sign sign(-J0) * (-1). At the far end the global cross-ratio
    is z ~ -1/x (the chart coordinate at x3 is 1/z: the cyclic relabelling inverts the cross-ratio), so the lift is
    L = i xi + Log(z e^{-i xi}), xi in (-pi, pi), cut at the cap x = 1 where the transverse circle collapses. The square
    roots are continuous products and the offset x0 - x3 is computed directly (no cancellation). The form is the global
    w = -4i s t d^4x0 / prod x0i^2, equal to the chart form at every cusp.

    Returns the period of F w over the torus divided by (2 pi i)^4 M[F], for F = 1, z^p (each p), log^2 z + pi^2 and
    log^4 z, and the range of L on the quadrature nodes (max |Re L|, max |Im L| - pi). Near the caps L is a small
    disc around +-i pi, of radius O(R_Y/T). The tori must be small: |Re L| grows like 2 sqrt(2 R_Y (1+T)/T), so the
    radii must shrink with T; the defaults keep L near the unit-circle segment for T >~ 0.1 (at R_b = 0.05 it
    reaches |Re L| = 0.6, and 2.0 at angle 2.3). Both diagonals must be spacelike (T > 0).

    The second edge piece (near end at x4, far corners at x1) is congruent to this one: with both diagonals
    spacelike the relabelling i -> i+2 is a proper orthochronous rotation.

    `general`: weights f(L, I), I the four x0i^2; their periods divided by (2 pi i)^4 (not by M) under "general"."""
    import itertools
    import math
    from . import lorentzian_cusp as lc
    from . import lorentzian_edges as le

    if corner not in (1, 2):
        raise ValueError("corner must be 1 or 2")
    eta = np.diag([1.0, -1.0, -1.0, -1.0])
    msq = lambda v: (lambda w: w @ eta @ w)(np.asarray(v, complex))
    Z, X = lc.real_square_twistors(region, angle)
    p1, p2 = X[1] - X[0], X[2] - X[1]
    s_loc = msq(p1 + p2).real
    s, t = msq(X[2] - X[0]).real, msq(X[3] - X[1]).real
    if s >= 0:
        raise ValueError("the corner parametrisation needs s < 0")
    e1, e2 = le._transverse_basis(p1, p2)
    J0 = float(np.linalg.det(np.array([p1, p2, e1, e2]).T).real)
    T = t / s
    if not T > 0:
        raise ValueError("the corners of Proposition T'' need both diagonals spacelike (T = t/s > 0); "
                         "for T < -1 corner 2 is centred at v* = -b k e")
    grid = np.linspace(0, 2 * np.pi, 3601)
    a_s = grid[int(np.argmax([np.real((np.cos(q) * e1 + np.sin(q) * e2) @ eta @ (X[1] - X[3])) for q in grid]))]
    E, Ep = np.cos(a_s) * e1 + np.sin(a_s) * e2, -np.sin(a_s) * e1 + np.cos(a_s) * e2
    sq, k, C2 = math.sqrt(abs(s_loc)), math.sqrt(T / (T + 1)), 2 * math.sqrt(T * (1 + T))

    def offset(psi, chi, xi, q):                            # x0 - x3
        b, Y = R_b * np.exp(1j * psi), R_Y * np.exp(1j * chi)
        x = -np.exp(-1j * xi)
        root_1mx = math.sqrt(2 * math.cos(xi / 2)) * np.exp(-1j * xi / 4)
        root_Y = math.sqrt(R_Y) * np.exp(1j * chi / 2)
        if corner == 1:
            A = Y * (1 - b * (1 - x))
            r = b * np.sqrt(1 - b) * root_1mx * root_Y
            return b * A * p1 - b * p2 + sq * r * (np.cos(q) * E + np.sin(q) * Ep)
        rootP2 = np.sqrt((T + 1 - b) / (T + 1)) * root_1mx * root_Y
        ve, vp = b * (k + rootP2 * np.cos(q)), b * rootP2 * np.sin(q)
        a_ = (-T - (ve ** 2 + vp ** 2) / b + C2 * ve / b) / (T + 1 - b) + Y
        return b * a_ * p1 - b * p2 + sq * (ve * E + vp * Ep)

    weights = {"1": (lambda L: 1.0 + 0 * L, 1.0)}
    weights.update({f"z^{p}": (lambda L, p=p: np.exp(p * L), np.sin(np.pi * p) / (np.pi * p)) for p in ps})
    weights["log^2 z + pi^2"] = (lambda L: L * L + np.pi ** 2, 2 * np.pi ** 2 / 3)
    weights["log^4 z"] = (lambda L: L ** 4, np.pi ** 4 / 5)
    x3 = X[2]
    shifts = [x3 - X[i] for i in range(4)]
    ang = 2 * np.pi * np.arange(n) / n
    gx, gw = np.polynomial.legendre.leggauss(nxi)
    tot = {key: 0j for key in weights}
    gen = {key: 0j for key in (general or {})}
    re_max, im_excess, h = 0.0, -np.inf, 1e-6
    for psi, chi in itertools.product(ang, ang):
        for xi, wx in zip(np.pi * gx, np.pi * gw):
            for q in ang:
                d0 = offset(psi, chi, xi, q)
                cols = []
                for m in range(4):
                    e = [0.0] * 4
                    e[m] = h
                    cols.append((offset(psi + e[0], chi + e[1], xi + e[2], q + e[3]) -
                                 offset(psi - e[0], chi - e[1], xi - e[2], q - e[3])) / (2 * h))
                I = [msq(d0 + shifts[i]) for i in range(4)]
                g = -4j * s * t / (I[0] * I[1] * I[2] * I[3]) * np.linalg.det(np.array(cols).T)
                L = 1j * xi + np.log(I[1] * I[3] * s / (I[0] * I[2] * t) * np.exp(-1j * xi))
                re_max, im_excess = max(re_max, abs(L.real)), max(im_excess, abs(L.imag) - np.pi)
                for key, (f, _) in weights.items():
                    tot[key] += g * f(L) * wx
                for key, f in (general or {}).items():
                    gen[key] += g * f(L, I) * wx
    scale = (2 * np.pi / n) ** 3 / (2j * np.pi) ** 4
    sign = float(np.sign(-J0)) * -1.0
    return {"ratios": {key: complex(sign * tot[key] * scale / m) for key, (_, m) in weights.items()},
            "general": {key: complex(sign * v * scale) for key, v in gen.items()},
            "max_abs_re_L": float(re_max), "max_im_L_minus_pi": float(im_excess)}

def attachment_report(exponent: float = 0.2, eta: float = 0.3, T: float = 1.7, R: float = 0.05,
                      edge_piece: bool = False) -> dict:
    """Plain numbers for the solver: how far the Lorentzian chain is attached to the local chains.

    For the weight z^exponent at s = -1, t = -T: the regulated corner against its torus term at the
    three corners of an edge piece (full integrand), the dictionary with the weighted chart, the
    growth condition of Theorem A, and the two places where the model's chains stop being chains
    for the full integrand. With `edge_piece` also the whole edge piece against the three corner
    terms (about a minute).
    """
    from . import cusp_local as cl

    if not -0.5 <= exponent <= 0.5 or not 0 < eta < 0.5 or not T > 0:
        raise ValueError("need |exponent| <= 1/2, 0 < eta < 1/2 and T > 0")
    f = lambda L: np.exp(exponent * L)
    pair = lambda v: [float(np.real(v)), float(np.imag(v))]
    near = full_near_end(f, eta, R, T)
    out = {"exponent": exponent, "eta": eta, "T": T, "R": R,
           "near_corner": {"regulated_square": pair(near["square"]), "torus_term": pair(near["torus_over_factor_squared"]),
                           "difference": float(abs(near["square"] - near["torus_over_factor_squared"])),
                           "bound_on_far_propagator": float(near["bound"])},
           "far_corners": []}
    for corner in (1, 2):
        far = far_end_corner(f, eta, T, corner)
        out["far_corners"].append({"corner": corner, "regulated_rectangle": pair(far["rectangle"]),
                                   "torus_term": pair(far["torus_over_factors"]),
                                   "difference": float(abs(far["rectangle"] - far["torus_over_factors"]))})
    chart = chart_dictionary()
    out["weighted_chart"] = {"constants": [pair(c) for c in chart["constants"]], "t_over_s": chart["t"] / chart["s"],
                             "largest_spread": float(max(chart["constant_spread"])),
                             "on_divisor": {str(k): float(v) for k, v in chart["on_divisor"].items()}}
    out["keyhole_tube"] = []
    for name, corner, position, radius in (("near corner", 0, 0.03, R), ("middle of the edge", 0, 0.5, 0.02),
                                           ("first far corner", 0, 0.95, 0.001), ("second far corner", 2, 0.05, 0.02),
                                           ("middle of the edge (3,4)", 2, 0.6, 0.02)):
        while (tube_bound_far if corner == 2 else tube_bound)(position, radius, T) >= 0.9:
            radius /= 2
        tube = keyhole_tube(f, eta, T, position, radius, corner)
        out["keyhole_tube"].append({"where": name, "radius": radius, "keyhole": pair(tube["keyhole"]),
                                    "product": pair(tube["product"]), "arc": pair(tube["arc"]), "defect": tube["defect"]})
    one = slice_integrals(f, T, 0.5, 0.003, 0.4)
    out["one_slice"] = {"real_line": pair(one["real_line"]), "loop": pair(one["loop"]), "difference": float(one["difference"])}
    density = [lorentzian_modulus_density(b, eta, 1.0, exponent) for b in (1e-4, 1e-5)]
    out["theorem_A_growth"] = {"density_exponent_in_beta": float(np.log(density[1] / density[0]) / np.log(0.1)),
                               "integrable_at_the_cusp": bool(exponent < eta),
                               "expected": eta - 1 - max(exponent, 0.0)}
    beta, theta, psi = 0.3, 0.4, 1.0
    c = 2 * np.sqrt(T * (1 + T))
    rho = (c * np.cos(theta) / (2 * np.cos(psi / 2))) ** 2 * np.exp(1j * psi)
    kappa = np.sqrt(rho) * np.cos(theta)
    alpha = float(np.real(-T * (1 - beta) - rho + c * kappa)) / (T + beta)
    out["constraints"] = {
        "far_propagator_at_centre_of_disc": float(abs(far_propagator_ratio(beta, T * (1 - beta) / ((T + 1) * beta), 0j, 0.0, T))),
        "far_propagator_at_x_minus_one_cusp_1": float(abs(far_propagator_ratio(0.0, 1.0, -1 + 0j, theta, T))),
        "x04_squared_on_rotated_ray": float(abs(cl.full_invariants(alpha, beta, rho, kappa, T, 0.0)[3])),
        "at": {"beta": beta, "transverse_angle": theta, "psi": psi, "alpha": alpha, "modulus_of_rho": float(abs(rho))}}
    if edge_piece:
        whole = edge_piece_against_corners(exponent, eta, T, R, one_dimensional=True)
        out["edge_piece"] = {"eta_squared_times_edge_piece": pair(whole["eta_squared_times_edge_piece"]),
                             "eta_squared_times_corner_terms": pair(eta ** 2 * whole["corners"]),
                             "eta_times_remainder": pair(whole["eta_times_remainder"])}
    return out


def loop_functional(p: float, eta: float) -> complex:
    """i int_{-pi}^{pi} (1 + e^(-i phi))^eta e^(i p phi) d phi = 2 pi i Gamma(1+eta) / (Gamma(1+p) Gamma(1+eta-p)):
    the regulated circle functional of z^p. At eta = 0 it is 2 pi i sin(pi p)/(pi p)."""
    from scipy.special import gamma, rgamma

    return complex(2j * pi * gamma(1 + eta) * rgamma(1 + p) * rgamma(1 + eta - p))


def single_pole_from_faces(p: float, T: float, radius: float = 0.1, n: int = 40) -> dict:
    """The single pole of an edge piece from the faces of its regularised chain, for z^p, -1 < p < 0.

    With p < 0 the keyhole is 2 i sin(pi p) times an integral over the two lips, and the edge piece
    is -2 i sin(pi p) kappa_eta J with

        J = int beta^(eta-1) (1-beta)^(eta-p) y^(eta-1) (1+y)^(-1-p) (1-x)^eta x^(-1-p) <r^(p-1)>,

    over 0 < beta < 1, y > 0, 0 < x < 1, r the ratio of `far_propagator_ratio`. Its expansion is
    J = (2/|p|)/eta^2 + j1/eta + O(1), and j1 is a sum over the divisors the chain meets, each a
    finite part at eta = 0 (radial coordinates beta, y, b = 1 - beta, Y = y/b, Y_2 at the corners):

      corners               the three corners with weights 1, 1/2, 1/2: 2 d/d eta B(-p, 1 + eta) at 0
      edge_12               the prolongation of the edge (1,2): the density is dy/(|p| y (1+y)), finite part 0
      edge_23               the edge (2,3): d beta/(|p| beta (1-beta)), finite part 0
      edge_34               the edge (3,4) from x_3 to the hyperplane beta = 0: log((T+1)/T)/|p|
      divisor_over_x3       the divisor over the cusp x_3, both halves, computed numerically; it is
                            exactly -log((T+1)/T)/|p| (`divisor_over_x3`), returned as divisor_exact

    The full single pole is 2 d/d eta B(-p, 1+eta) at eta = 0 (`cusp_local.edge_piece_singular_part`),
    which is the corner term, so the other faces must sum to zero: the last two entries cancel.
    `exact` is that full single pole. Returns the pieces, their sum, the exact value, and both in
    the normalisation of the reduced form (times -2 i sin(pi p)).
    """
    from scipy.special import digamma

    if not -1 < p < 0 or not T > 0:
        raise ValueError("need -1 < p < 0 and T > 0")
    c = 2 * np.sqrt(T * (1 + T))
    if not 0 < radius <= T * T / (c * c):
        raise ValueError("need 0 < radius <= T/(4 (T+1)), so that the corner region is inside its half of the divisor")
    ap = abs(p)
    t, wt = _panels(n, np.linspace(0.0, 1.0, 5))
    x, wx = t ** (1 / ap), wt / ap                                         # x^(-1-p) dx = dt/|p|

    def g12(y):
        y = np.asarray(y, dtype=float)[..., None]
        return (1 + y[..., 0]) ** (-1 - p) * np.sum(wx * (1 + y * x) ** (p - 1), axis=-1)

    u, wu = _panels(n, np.linspace(0.0, 1.0, 9))
    s, ws = _panels(n, np.linspace(0.0, 40.0, 41))
    edge_12 = float(np.sum(wu * (g12(u) - 1 / ap) / u) + np.sum(ws * g12(np.exp(s))))

    tt, ww = np.polynomial.legendre.leggauss(2 * n)

    def angle_average(Y, xx, restricted):
        """(1/pi) int N0^(p-1) d theta over (theta_min, pi), or over (0, pi) if not restricted."""
        amplitude = (c / T) * np.sqrt((1 - xx) * Y)
        low = np.arccos(np.minimum(1.0, 1.0 / np.maximum(amplitude, 1e-300))) if restricted else np.zeros_like(amplitude)
        theta = low[..., None] + (pi - low[..., None]) * 0.5 * (tt + 1)
        weights = (pi - low[..., None]) * 0.5 * ww / pi
        N0 = 1 + (1 + 1 / T) * Y[..., None] - amplitude[..., None] * np.cos(theta)
        return np.sum(weights * N0 ** (p - 1), axis=-1)

    # the half of the divisor over x_3 nearer the first corner: sqrt((1-x) Y) cos(theta) <= T/c
    grid = np.linspace(0.0, 45.0, 91)
    kink = np.log(T * T / (c * c) / radius)
    if 0 < kink < 45:
        grid = np.sort(np.append(grid, kink))
    sY, wY = _panels(n // 2, grid)
    half = 0.0
    for Yi, wi in zip(radius * np.exp(sY), wY):
        x_cut = 1 - T * T / (c * c * Yi)
        tx, wtx = _panels(2 * n, np.array([0.0, 1.0] if x_cut <= 0 else [0.0, x_cut ** ap, 1.0]))
        xx = tx ** (1 / ap)
        half += wi * np.sum(wtx / ap * angle_average(np.full_like(xx, Yi), xx, True))
    v, wv = _panels(n, np.linspace(0.0, 1.0, 5))                         # Y = radius v^2 inside the corner region
    Yv = radius * v ** 2
    inner = np.sum(wx * angle_average(Yv[:, None] + 0 * x[None, :], x[None, :] + 0 * Yv[:, None], False), axis=-1)
    half += np.sum(wv * 2 / v * (inner - 1 / ap))
    divisor = float(half + np.log(radius) / ap)                              # one half with weight 1/2, twice

    corners = float(2 * (digamma(1.0) - digamma(1.0 + ap)) / ap)
    edge_34 = float(np.log((T + 1) / T) / ap)
    total = corners + edge_12 + 0.0 + edge_34 + divisor
    to_reduced = -2j * np.sin(pi * p)
    return {"p": p, "T": T, "radius": radius, "corners": corners, "edge_12": edge_12, "edge_23": 0.0,
            "edge_34": edge_34, "divisor_over_x3": divisor, "divisor_exact": -edge_34, "total": total, "exact": corners,
            "difference": abs(total - corners), "double_pole": 2 / ap,
            "reduced_form_total": complex(to_reduced * total), "reduced_form_exact": complex(to_reduced * corners)}


def _edge_12_integrand(beta, nu, u3, theta, p: float, T: float, log_u3=None):
    """The integrand of J (`single_pole_from_faces`) in the coordinates beta, nu = rho/beta, u3 = x03^2
    on the lips, without the factor beta^(eta-1) nu^eta:

        (1 - beta) u3^(-1-p) (u3 + nu)^(p-1) (u3 + nu + 1 - beta)^(-1-p) r^(p-1),

    from y = (u3 + nu)/(1 - beta), x = u3/(u3 + nu), d y d x = d nu d u3/((1 - beta)(u3 + nu)), and
    r = x04^2/t at the transverse angle theta. With `log_u3` the power u3^(-p) is taken on that
    branch of log u3 (for u3 on the circle of the keyhole, where arg u3 runs from 0 to -2 pi)."""
    c = 2 * np.sqrt(T * (1 + T))
    rho = beta * nu
    alpha = (u3 + rho) / (1 - beta)
    m4 = T * (1 - beta) + alpha * (T + beta) + rho - c * np.sqrt(rho) * np.cos(theta)
    if log_u3 is None:
        zeta_p = ((u3 + nu) * m4 / ((u3 + nu + 1 - beta) * u3 * T)) ** p
    else:
        zeta_p = np.exp(p * (np.log((u3 + nu) * m4 / ((u3 + nu + 1 - beta) * T)) - log_u3))
    return (1 - beta) * T * zeta_p / ((u3 + nu) * (u3 + nu + 1 - beta) * u3 * m4)


def divisor_over_x3(p: float, T: float, d1: float, d2: float, quadrature: bool = True, dps: int = 15) -> dict:
    """The regulated integral over the divisor over the cusp x_3 (Proposition R, GATE_6_GLOBAL section 7):

        I(d1, d2) = (1/pi) int_0^oo du u^(-1-p) int d^2 v (u + |v|^2)^(p-1+d1) [a (u + |v - v0|^2)]^(p-1+d2),

    a = (T+1)/T, |v0|^2 = 1/a, against its closed form
    a^(-d1) Gamma(-p) Gamma(1-p-d1-d2) Gamma(d1) Gamma(d2) / (Gamma(1-p-d1) Gamma(1-p-d2) Gamma(d1+d2)).
    The quadrature does the u integral as a hypergeometric function and the v integral in polar
    coordinates on the half nearer 0, the other half by the reflection v -> v0 - v (mpmath; a minute).
    """
    import mpmath as mp

    if not -1 < p < 0 or not T > 0 or not 0 < d1 < 1 + p or not 0 < d2 < 1 + p:
        raise ValueError("need -1 < p < 0, T > 0 and 0 < d1, d2 < 1 + p")
    old = mp.mp.dps
    mp.mp.dps = dps
    try:
        p, T, d1, d2 = (mp.mpf(v) for v in (p, T, d1, d2))
        a = (T + 1) / T
        closed = (a ** (-d1) * mp.gamma(-p) * mp.gamma(1 - p - d1 - d2) * mp.gamma(d1) * mp.gamma(d2)
                  / (mp.gamma(1 - p - d1) * mp.gamma(1 - p - d2) * mp.gamma(d1 + d2)))
        out = {"closed_form": float(closed), "finite_part_of_each_half": float(-mp.log(a) / -p)}
        if quadrature:
            d = 1 / mp.sqrt(a)
            s = -p

            def u_integral(P, Q, l1, l2):                     # int_0^oo u^(s-1) (u+P)^(-l1) (u+Q)^(-l2) du
                return P ** (s - l1) * Q ** (-l2) * mp.beta(s, l1 + l2 - s) * mp.hyp2f1(l2, s, l1 + l2, 1 - P / Q)

            def both(P, Q):
                return u_integral(P, Q, 1 - p - d1, 1 - p - d2) + u_integral(P, Q, 1 - p - d2, 1 - p - d1)

            def radial(phi):
                cos = mp.cos(phi)
                F = lambda r: both(r * r, r * r - 2 * r * d * cos + d * d) * r
                return mp.quad(F, [0, d / 4, d / (2 * cos)]) if cos > 0 else mp.quad(F, [0, d / 4, d, mp.inf])

            half = 2 * (mp.quad(radial, [0, mp.pi / 4, mp.pi / 2]) + mp.quad(radial, [mp.pi / 2, mp.pi]))
            out["quadrature"] = float(a ** (p - 1 + d2) / mp.pi * half)
            out["relative_difference"] = abs(out["quadrature"] / out["closed_form"] - 1)
        return out
    finally:
        mp.mp.dps = old


def keyhole_bracket_rule(radius: float, p, n: int = 24):
    """Nodes, weights and log u for the bracket of Proposition R' (GATE_6_GLOBAL section 7):

        int_radius^oo g(u) du  -  (1 - e^(2 pi i p))^(-1) oint_{|u| = radius} g(u) du,

    g on the lower lip of the keyhole (arg u = 0, the side that continues the real alpha line) and
    the circle run clockwise from arg u = 0 to -2 pi, with log u continued along it. The keyhole of
    g is (1 - e^(2 pi i p)) times this. For a g carrying u^(-p) the bracket does not depend on the
    radius, is analytic in p away from the integers, and for Re p < 0 tends to the integral over the
    lip as the radius tends to 0: it is the continuation in p of that integral.
    """
    if not 0 < radius < 1 or abs(np.exp(2j * pi * p) - 1) < 1e-12:
        raise ValueError("need 0 < radius < 1 and p not an integer")
    s, ws = _panels(n, np.linspace(np.log(radius), 0.0, 6))              # lower lip from the circle to 1
    t, wt = _panels(n, np.linspace(0.0, 1.0, 4))
    far, w_far = 1 / t, wt / t ** 2                                       # and from 1 to infinity
    phi, w_phi = _panels(n, np.linspace(0.0, 2 * pi, 9))                 # clockwise: arg u from 0 to -2 pi
    ring = radius * np.exp(-1j * phi)
    w_ring = -(-1j * ring * w_phi) / (1 - np.exp(2j * pi * p))
    u = np.concatenate([np.exp(s).astype(complex), far.astype(complex), ring])
    logs = np.concatenate([s.astype(complex), np.log(far).astype(complex), np.log(radius) - 1j * phi])
    return u, np.concatenate([np.exp(s) * ws, w_far, w_ring]), logs


def _log_to_zero(top: float, n: int, a: float, depth: float = 40.0, panels: int = 8):
    """Nodes and weights on (0, top) for an integrand ~ t^(a-1) at 0: Gauss in log t on (top e^-depth, top),
    and t = lo u^(1/a) on (0, lo), lo = top e^-depth."""
    t, wt = _panels(n, np.linspace(np.log(top) - depth, np.log(top), panels + 1))
    lo = top * np.exp(-depth)
    u, wu = _legendre(n, 0.0, 1.0)
    return (np.concatenate([lo * u ** (1 / a), np.exp(t)]),
            np.concatenate([lo / a * u ** (1 / a - 1) * wu, np.exp(t) * wt]))


def _towards_end(length: float, n: int, a: float, depth: float = 1e-14, panels: int = 12):
    """Distances d in (0, length) from an end and weights, for an integrand ~ d^(a-1) at d = 0: Gauss in log d on
    (depth length, length), and d = d0 u^(1/a) below d0 = depth length. The distances are returned exactly, so a
    caller can use them where a difference of two close numbers would round."""
    t, wt = _panels(n, np.linspace(np.log(depth * length), np.log(length), panels + 1))
    u, wu = _legendre(n, 0.0, 1.0)
    d0 = depth * length
    return (np.concatenate([d0 * u ** (1 / a), np.exp(t)]),
            np.concatenate([d0 / a * u ** (1 / a - 1) * wu, np.exp(t) * wt]))


def edge_12_region(p: float, eta: float, T: float, chart: str = "beta", R: float = 0.05, cut: float = 0.5,
                   tube: float = 0.05, n: int = 24, keep_circle=None, radius=None, rule: str = "graded") -> dict:
    """A one-divisor region of the keyhole chain next to the prolongation of the edge (1,2), for z^p.

    Coordinates beta, nu = rho/beta and u3 = x03^2 on the keyhole. The region with nu < cut and
    u3 + nu >= tube (outside the tube around the edge (2,3)) has the radial coordinate beta < R
    (chart "beta"); the region with nu >= cut has the radial coordinate rho < R cut (chart "rho"),
    with n = beta/rho < 1/cut. In each the integral is int_0 lambda^(eta-1) F(lambda) d lambda with F
    holomorphic on the disc, so by Lemma T2 it equals the circle integral over e^(2 pi i eta) - 1.
    Returns both sides.

    Where u3 reaches 0 the u3 integral is the keyhole of this integrand divided by (1 - e^(2 pi i p)):
    for p < 0 the integral over the lower lip (arg u3 = 0), and in general (`keep_circle`, the default
    for p > 0) the bracket of `keyhole_bracket_rule`, the lower lip from `radius` (default tube/4) to
    infinity minus the circle |u3| = radius over (1 - e^(2 pi i p)), which is the continuation in p
    of the lip integral and does not depend on the radius while the circle stays within a quarter
    of the distance to the other zeros. -1 < p < 1 - eta, p not 0.

    `rule` chooses the fibre quadrature. "graded" (the default since run 48): in the beta chart, nu in
    (0, tube/2) by log panels with an end piece for nu^eta, and nu in (tube/2, tube) by panels geometric
    towards nu = tube, where the u3 integral behaves like (tube - nu)^(-p), with tube - nu passed exactly;
    in the rho chart, beta/rho by log panels towards 0, where the integrand has a power-law end. "smoothstep"
    is the earlier rule (the map S(a) = 10a^3 - 15a^4 + 6a^5 in the beta chart, two Gauss panels in
    beta/rho), kept so that earlier recorded numbers reproduce. It converges only algebraically: in the rho
    chart about 4e-7 relative at n = 24, and in the beta chart for p > 0 (GATE_6_PROOF section 6, run 48).
    """
    if rule not in ("graded", "smoothstep"):
        raise ValueError('rule is "graded" or "smoothstep"')
    if chart not in ("beta", "rho") or not -1 < p < 1 - eta or abs(p) < 1e-9 or not 0 < eta < 1 or not T > 0:
        raise ValueError('chart is "beta" or "rho"; need -1 < p < 1 - eta, p not 0, 0 < eta < 1 and T > 0')
    if not 0 < tube <= cut or not 0 < R <= 0.1 or not R * cut <= 0.05:
        raise ValueError("need 0 < tube <= cut, R <= 0.1 and R cut <= 0.05")
    keep_circle = p > 0 if keep_circle is None else bool(keep_circle)
    radius = tube / 4 if radius is None else float(radius)
    if keep_circle and not 0 < radius <= tube / 4:
        raise ValueError("the circle of the keyhole needs 0 < radius <= tube/4")
    if not keep_circle and p > 0:
        raise ValueError("for p > 0 the circle of the keyhole cannot be shrunk")
    ap = abs(p)
    theta, w_theta = _transverse(eta, 16)
    t, wt = _panels(n, np.linspace(0.0, 1.0, 4))
    far, w_far = 1 / t, wt / t ** 2                                         # u3 on (1, oo)

    def third(lower):
        """nodes, weights and log u3 for the u3 integral from `lower` to infinity, or, for lower = 0,
        the keyhole divided by (1 - e^(2 pi i p))."""
        if lower > 0.0:
            if lower >= 1.0:
                u = lower + np.concatenate([t, far])
                return u, np.concatenate([wt, w_far]), np.log(u)
            s, ws = _panels(n, np.linspace(np.log(lower), 0.0, 6))          # resolves u3^(-1-p) near a small lower end
            u = np.concatenate([np.exp(s), far])
            return u, np.concatenate([np.exp(s) * ws, w_far]), np.log(u)
        if not keep_circle:
            near, w_near = t ** (1 / ap), wt * t ** (1 / ap - 1) / ap      # u3^(-1-p) is integrable at 0
            u = np.concatenate([near, far])
            return u, np.concatenate([w_near, w_far]), np.log(u)
        return keyhole_bracket_rule(radius, p, n)

    def fibre(radial):
        """F at a complex value of the radial coordinate, the power of the radial coordinate removed."""
        total = 0.0
        if chart == "beta":
            beta = radial
            a, wa = _panels(n, np.linspace(0.0, 1.0, 3))
            # inside nu < tube the u3 integral behaves like (tube - nu)^(-p) as nu -> tube, and nu^eta at 0
            if rule == "smoothstep":
                # nu = tube S(a) with S(a) = 10 a^3 - 15 a^4 + 6 a^5, flat at both ends
                smooth, d_smooth = 10 * a ** 3 - 15 * a ** 4 + 6 * a ** 5, 30 * a ** 2 * (1 - a) ** 2
                inner = (tube * smooth, tube * d_smooth * wa, tube - tube * smooth)
            else:
                x1, w1 = _log_to_zero(0.5 * tube, n, 1 + eta)
                d2, w2 = _towards_end(0.5 * tube, n, min(1.0, 1 - p))
                inner = (np.concatenate([x1, tube - d2]), np.concatenate([w1, w2]), np.concatenate([tube - x1, d2]))
            outer = (tube + (cut - tube) * a, (cut - tube) * wa, np.zeros(len(a)))
            for nus, w_nus, lowers in (inner, outer):
                for nu, w_nu, lower in zip(nus, w_nus, lowers):
                    u3, w3, logs = third(lower)
                    g = _edge_12_integrand(beta, nu, u3[:, None], theta, p, T, logs[:, None])
                    total = total + w_nu * nu ** eta * np.dot(w3, g @ w_theta)
            return total
        rho = radial
        a, wa = _panels(n, np.linspace(0.0, 1.0, 3))
        u3, w3, logs = third(0.0)
        U = u3[:, None]
        if rule == "smoothstep":
            ratios, w_ratios = a / cut, wa / cut
        else:                                                                # log panels: a power-law end at 0
            ratios, w_ratios = _log_to_zero(1 / cut, n, 1.0)
        for ratio, w_ratio in zip(ratios, w_ratios):                         # ratio = beta/rho in (0, 1/cut)
            g = _edge_12_integrand(ratio * rho, 1 / ratio, U, theta, p, T, logs[:, None]) / ratio ** 2   # d beta d nu = d rho d n / n
            total = total + w_ratio * np.dot(w3, g @ w_theta)
        return total

    top = R if chart == "beta" else R * cut
    seg, w_seg = _segment(top, eta, 12)
    cir, w_cir = _circle(top, eta, 12)
    segment = sum(w * fibre(complex(z)) for z, w in zip(seg, w_seg))
    circle = sum(w * fibre(complex(z)) for z, w in zip(cir, w_cir)) / (np.exp(2j * pi * eta) - 1)
    return {"chart": chart, "rule": rule, "segment": complex(segment), "circle_over_factor": complex(circle),
            "difference": float(abs(segment - circle))}


def near_x3_charts() -> dict:
    """Exact forms of the three charts of Proposition R, part 2 (sympy). All values True.

    b = 1 - beta, rho_t = rho/beta. b-chart: radial b, fibre P = rho_t/b^2, U = u3/b^2.
    lambda-chart: radial lam = rho_t/b, fibre q = b^2/rho_t, V = u3/rho_t. alpha-chart: radial
    alpha, fibre bb = b/alpha, tau = rho_t/(alpha b). In each, x02^2, x03^2, x04^2 are the radial
    coordinate (squared for x03^2) times a function of the fibre and the radial coordinate, x01^2 is
    -1 at the cusp, and the Jacobian of (alpha, beta, rho) is the cube of the radial coordinate
    times a fibre function, so the form is radial^(2 eta - 1) times a function holomorphic in it.
    """
    import sympy as sp

    T, c, th = sp.symbols("T c theta", positive=True)
    zero = lambda e: sp.simplify(e) == 0

    def invariants(alpha, beta, rho, kappa):
        w = -alpha * beta - rho
        return w, w - beta, w + alpha, -T * (1 - beta) - alpha * (T + beta) - rho + c * kappa

    out = {}
    b, P, U = sp.symbols("b P U", positive=True)
    rho, alpha = b ** 2 * (1 - b) * P, b * (U + (1 - b) * P)
    w, u1, u3, u4 = invariants(alpha, 1 - b, rho, b * sp.sqrt((1 - b) * P) * sp.cos(th))
    J = sp.Matrix([alpha, 1 - b, rho]).jacobian([b, P, U]).det()
    out.update({"b: x03^2 = b^2 U": zero(u3 - b ** 2 * U),
                "b: x02^2 = -b (1-b)(U+P)": zero(w + b * (1 - b) * (U + P)),
                "b: x01^2 = -(1-b)(1 + b (U+P))": zero(u1 + (1 - b) * (1 + b * (U + P))),
                "b: x04^2/b at b = 0 is -(T + (T+1)(U+P) - c sqrt(P) cos)":
                    zero(sp.limit(u4 / b, b, 0) + T + (T + 1) * (U + P) - c * sp.sqrt(P) * sp.cos(th)),
                "b: |J| = b^3 (1-b)": zero(J ** 2 - (b ** 3 * (1 - b)) ** 2)})
    lam, q, V = sp.symbols("lambda q V", positive=True)
    b2 = q * lam
    rho, alpha = q * lam ** 2 * (1 - b2), lam * (V + 1 - b2)
    w, u1, u3, u4 = invariants(alpha, 1 - b2, rho, lam * sp.sqrt(q * (1 - b2)) * sp.cos(th))
    J = sp.Matrix([alpha, 1 - b2, rho]).jacobian([lam, q, V]).det()
    out.update({"lambda: x03^2 = V q lam^2": zero(u3 - V * q * lam ** 2),
                "lambda: x02^2 = -lam (1 - q lam)(V+1)": zero(w + lam * (1 - b2) * (V + 1)),
                "lambda: x01^2 = -(1 - q lam)(1 + lam (V+1))": zero(u1 + (1 - b2) * (1 + lam * (V + 1))),
                "lambda: x04^2/lam at lam = 0 is -(T q + (T+1)(V+1) - c sqrt(q) cos)":
                    zero(sp.limit(u4 / lam, lam, 0) + T * q + (T + 1) * (V + 1) - c * sp.sqrt(q) * sp.cos(th)),
                "lambda: |J| = q lam^3 (1 - q lam)": zero(J ** 2 - (q * lam ** 3 * (1 - b2)) ** 2)})
    a, bb, tau = sp.symbols("alpha bb tau", positive=True)
    b3 = bb * a
    rho = tau * bb * a ** 2 * (1 - b3)
    w, u1, u3, u4 = invariants(a, 1 - b3, rho, a * sp.sqrt(tau * bb * (1 - b3)) * sp.cos(th))
    J = sp.Matrix([a, 1 - b3, rho]).jacobian([a, bb, tau]).det()
    out.update({"alpha: x03^2 = bb alpha^2 (1 - tau (1 - bb alpha))": zero(u3 - bb * a ** 2 * (1 - tau * (1 - b3))),
                "alpha: x02^2 = -alpha (1 - bb alpha)(1 + tau bb alpha)": zero(w + a * (1 - b3) * (1 + tau * b3)),
                "alpha: x01^2 = -(1 - bb alpha)(1 + alpha (1 + tau bb alpha))": zero(u1 + (1 - b3) * (1 + a * (1 + tau * b3))),
                "alpha: x04^2/alpha at alpha = 0 is -(T bb + T + 1 - c sqrt(tau bb) cos)":
                    zero(sp.limit(u4 / a, a, 0) + T * bb + T + 1 - c * sp.sqrt(tau * bb) * sp.cos(th)),
                "alpha: |J| = bb alpha^3 (1 - bb alpha)": zero(J ** 2 - (bb * a ** 3 * (1 - b3)) ** 2)})
    return out


def _x3_integrand(chart: str, radial, f1, f2, theta, p: float, eta: float, T: float, log_f2=None):
    """The integrand of one chart of Proposition R, part 2, without radial^(2 eta - 1): fibre (P, U) in
    the b-chart, (q, V) in the lambda-chart (U, V the keyhole variable, `log_f2` its logarithm on the
    keyhole), (bb, tau) in the alpha-chart (lips only). Arrays broadcast."""
    c = 2 * np.sqrt(T * (1 + T))
    C = np.cos(theta)
    if chart == "b":
        b, F, K = radial, f1, f2
        x03, x02 = b * b * K, -b * (1 - b) * (K + F)
        x01 = -(1 - b) * (1 + b * (K + F))
        x04 = -b * (T + (K + (1 - b) * F) * (T + 1 - b) + b * (1 - b) * F - c * np.sqrt((1 - b) * F) * C)
        A = -x02 * x04 / (x01 * b * b * T)
        weight = b ** 4 * (1 - b) ** (1 + eta) * F ** eta
    elif chart == "lambda":
        lam, F, K = radial, f1, f2
        b = F * lam
        x03, x02 = K * F * lam * lam, -lam * (1 - b) * (K + 1)
        x01 = -(1 - b) * (1 + lam * (K + 1))
        x04 = -lam * (T * F + (K + 1 - b) * (T + 1 - b) + b * (1 - b) - c * np.sqrt(F * (1 - b)) * C)
        A = -x02 * x04 / (x01 * F * lam * lam * T)
        weight = lam ** 4 * F ** (1 + eta) * (1 - b) ** (1 + eta)
    else:
        a, B, Tau = radial, f1, f2
        b = B * a
        x03 = B * a * a * (1 - Tau * (1 - b))
        x02 = -a * (1 - b) * (1 + Tau * b)
        x01 = -(1 - b) * (1 + a * (1 + Tau * b))
        x04 = -a * (T * B + T + 1 - b + Tau * b * (1 - b) - c * np.sqrt(Tau * B * (1 - b)) * C)
        zeta = -x02 * x04 / (x01 * x03 * T)
        return zeta ** p / (x01 * x02 * x03 * x04) * a ** 4 * B ** (1 + eta) * Tau ** eta * (1 - b) ** (1 + eta)
    log_k = np.log(f2) if log_f2 is None else log_f2
    return np.exp(p * (np.log(A) - log_k)) / (x01 * x02 * x03 * x04) * weight


def _x3_fibre(chart: str, radial, p: float, eta: float, T: float, box, keep: float, r0: float, n: int,
              moving: bool = False):
    """The fibre integral of one chart of Proposition R, part 2, at a (complex) radial value, over a
    fibre box with fixed boundaries, the power radial^(2 eta - 1) removed. In the b- and lambda-charts
    the keyhole variable (U, resp. V) runs over the lower lip from the circle of radius r0 (1 + fibre)
    to `keep` and the circle, divided by (1 - e^(2 pi i p)); in the alpha-chart over the lips only.
    With `moving` (b-chart) the lip ends where alpha/b = keep, that is at U = keep - (1 - b) P, which
    moves with b: for complex b the lip runs to that complex end (Lemma M)."""
    c = 2 * np.sqrt(T * (1 + T))
    th, w_th = _transverse(eta, 16)
    one, w_one = _legendre(n, 0.0, 1.0)
    if chart in ("b", "lambda"):
        f1, w1 = _legendre(n, *box)
        radius = r0 * (1 + f1)
        end = keep - (1 - radial) * f1 if (moving and chart == "b") else keep + 0 * f1
        span = np.log(end + 0j) - np.log(radius)
        s = np.log(radius)[:, None] + span[:, None] * one
        lip, w_lip = np.exp(s), np.exp(s) * span[:, None] * w_one
        phi, w_phi = _panels(n, np.linspace(0.0, 2 * pi, 9))
        ring = radius[:, None] * np.exp(-1j * phi)
        w_ring = -(-1j * ring * w_phi) / (1 - np.exp(2j * pi * p))
        K = np.concatenate([lip, ring], axis=1)
        wK = np.concatenate([w_lip.astype(complex), w_ring], axis=1)
        logK = np.concatenate([s, np.log(radius)[:, None] - 1j * phi], axis=1)
        g = _x3_integrand(chart, radial, f1[:, None, None], K[..., None], th, p, eta, T, logK[..., None])
        return np.einsum("i,ij,ijk,k->", w1, wK, g, w_th)
    a = radial
    k = 4.0
    bb, w_bb = box[0] * one ** k, box[0] * k * one ** (k - 1) * w_one          # resolves bb^(eta - p) at 0
    tau, w_tau = _legendre(n, *box[1:])
    g = _x3_integrand("alpha", a, bb[:, None, None], tau[None, :, None], th, p, eta, T)
    return np.einsum("i,j,ijk,k->", w_bb, w_tau, g, w_th)


def near_x3_region(p: float, eta: float, T: float, chart: str = "b", R: float = 0.05, box=None,
                   keep: float = None, r0: float = 0.01, n: int = 12, moving: bool = False) -> dict:
    """Proposition R, part 2: a region next to the cusp x_3 in one of its three charts, with fixed
    fibre boundaries away from the tubes. The form is radial^(2 eta - 1) times a function holomorphic
    in the radial coordinate on |radial| <= R, so by Lemma T2 (exponent 2 eta) the segment equals the
    circle over e^(4 pi i eta) - 1. The circle of the keyhole is kept (|u3| = r0 (b^2 + rho/beta),
    fixed in the fibre of the b- and lambda-charts), so any -1 < p < 1 - eta, p not 0, is allowed.
    Default boxes: b-chart P in (0.1, 0.25), lambda-chart q in (0.2, 0.6), alpha-chart bb in (0, 0.5)
    and tau in (0.1, 0.3), chosen for T near 1.7 to stay away from the direction of the edge (3,4).
    With `moving` (b-chart) the lip ends on alpha/b = keep, a boundary that moves with b (Lemma M).
    """
    defaults = {"b": ((0.1, 0.25), 1.0), "lambda": ((0.2, 0.6), 2.0), "alpha": ((0.5, 0.1, 0.3), None)}
    if chart not in defaults or not -1 < p < 1 - eta or abs(p) < 1e-9 or not 0 < eta < 0.5 or not T > 0:
        raise ValueError('chart is "b", "lambda" or "alpha"; need -1 < p < 1 - eta, p not 0, 0 < eta < 1/2, T > 0')
    if not 0 < R <= 0.1:
        raise ValueError("need 0 < R <= 0.1")
    box = defaults[chart][0] if box is None else tuple(box)
    keep = defaults[chart][1] if keep is None else keep
    if chart == "alpha" and p > 0 and box[2] >= 1:
        raise ValueError("the alpha-chart has no circle: keep tau below 1")
    if moving and chart != "b":
        raise ValueError("the moving end is implemented in the b-chart")
    fibre = lambda z: _x3_fibre(chart, complex(z), p, eta, T, box, keep, r0, n, moving)
    seg, w_seg = _segment(R, 2 * eta, n)
    seg = seg.copy()
    seg[0] = 1e-13 * R                                     # the fibre function is analytic at 0
    cir, w_cir = _circle(R, 2 * eta, n)
    segment = sum(w * fibre(z) for z, w in zip(seg, w_seg))
    circle = sum(w * fibre(z) for z, w in zip(cir, w_cir)) / (np.exp(4j * pi * eta) - 1)
    return {"chart": chart, "segment": complex(segment), "circle_over_factor": complex(circle),
            "difference": float(abs(segment - circle))}


def _x34_integrand(b, c, x, theta, p: float, eta: float, T: float):
    """The integrand of the chart near the direction of (3,4), per db dc dx, without b^(2 eta - 1):
    c^(eta - 1) ((T+1-b)/(T+1))^eta (-T/((T+1) W x01^2)) z^p / x, with Y2 = c/(1 - x) and W = -x02^2/b,
    in the coordinates of Proposition T2 at the second far corner. Arrays broadcast."""
    k, cc = np.sqrt(T / (T + 1)), 2 * np.sqrt(T * (1 + T))
    Y = c / (1 - x)
    P2 = (T + 1 - b) * c / (T + 1)
    root = np.sqrt(P2 + 0j) * np.cos(theta)
    rr = k * k + 2 * k * root + P2
    Wv = ((-T - b * rr + cc * (k + root)) / (T + 1 - b) + Y) * (1 - b) + b * rr
    u1 = -b * Wv - (1 - b)
    L = np.log(-1 / x) + np.log(-Wv * (T + 1 - b) / (u1 * T))
    return c ** (eta - 1) * ((T + 1 - b) / (T + 1)) ** eta * np.exp(p * L) * (-T / ((T + 1) * Wv * u1)) / x


def _x34_fibre(b, p: float, eta: float, T: float, c_window, R_Y: float, Y_max: float, centre: float, n: int):
    """Next to x_3 near the direction of the edge (3,4), outside its tube: the fibre integral in the
    coordinates (c, theta', x) of Proposition T2 at the second far corner, c = (1 - x) Y2 real on the
    chain. The keyhole is the loop H (circle through x = 1 with the given centre), cut at |Y2| = Y_max
    (|1 - x| = c/Y_max) and joined there along that circle to the two lips at x = 1 - c/Y_max; the tube
    boundary is |1 - x| = c/R_Y. None depends on b. The window in c is split at the kink
    c = 2 (1 - centre) R_Y, where the tube boundary leaves the loop."""
    th, w_th = _transverse(eta, 16)
    kink = 2 * (1 - centre) * R_Y
    breaks = [c_window[0]] + ([kink] if c_window[0] < kink < c_window[1] else []) + [c_window[1]]
    cs, w_cs = _panels(n, np.array(breaks))
    total = 0.0
    for c, w_c in zip(cs, w_cs):
        lo = 2 * np.arccos(min(1.0, (c / R_Y) / (2 * (1 - centre))))       # outside the tube: |phi| >= lo
        hi = 2 * np.arccos(min(1.0, (c / Y_max) / (2 * (1 - centre))))     # the cut |Y2| = Y_max: |phi| = hi
        g = lambda x: _x34_integrand(b, c, x[:, None], th, p, eta, T) @ w_th
        if hi > lo:                                                         # the loop, both halves
            phi, w_phi = _panels(n, np.linspace(lo, hi, 5))
            for sign in (1, -1):
                x = centre - (1 - centre) * np.exp(-1j * sign * phi)
                total = total + w_c * np.sum(1j * (1 - centre) * np.exp(-1j * sign * phi) * w_phi * g(x))
        # the joining arcs on |1 - x| = c/Y_max: x = 1 - (c/Y_max) e^(i psi); the loop meets it at psi = -+hi/2
        rad = c / Y_max
        for a0, a1 in ((0.0, hi / 2), (-hi / 2, 0.0)):                      # lower lip -> loop; loop -> upper lip
            psi, w_psi = _legendre(n, a0, a1)
            x = 1 - rad * np.exp(1j * psi)
            total = total + w_c * np.sum(-1j * rad * np.exp(1j * psi) * w_psi * g(x))
    return total


def near_34_region(p: float, eta: float, T: float, R: float = 0.05, c_window=(0.005, 0.03), R_Y: float = 0.02,
                   Y_max: float = 2.0, centre: float = 0.3, n: int = 16) -> dict:
    """Proposition R, part 2, next to x_3 near the direction of the edge (3,4), outside its tube.

    In the coordinates (c, theta', x) of Proposition T2 at the second far corner the keyhole loop, the
    boundary of the tube and the joining point x = 1 - c/Y_max with the lips do not depend on b, also
    where the tube boundary crosses the keyhole (c near R_Y (2 - 2 centre) on the far side of the loop).
    The form is b^(2 eta - 1) times a function holomorphic in b, so the segment equals the circle over
    e^(4 pi i eta) - 1. The default window of c contains the crossing. The lips beyond the cut, whose
    end alpha/b = A_3 moves with b (Lemma M), are not included. The window must satisfy c_b < Y_max
    and sqrt(T/(T+1)) - sqrt(c_b) > sqrt(c_b/2 + R_Y) (the zero of x02^2 outside the unit disc of x). The
    square of the last inequality is not enough: it also holds for large c_b, where the claim fails.
    """
    if not -1 < p < 1 - eta or abs(p) < 1e-9 or not 0 < eta < 0.5 or not T > 0 or not 0 < R <= 0.1:
        raise ValueError("need -1 < p < 1 - eta, p not 0, 0 < eta < 1/2, T > 0 and 0 < R <= 0.1")
    if not 0 < c_window[0] < c_window[1] or not 0 <= centre < 0.5 or not 0 < R_Y < Y_max or R * Y_max >= 0.5:
        raise ValueError("need 0 < c_a < c_b, 0 <= centre < 1/2, 0 < R_Y < Y_max and R Y_max < 1/2")
    if c_window[1] >= Y_max or np.sqrt(T / (T + 1)) - np.sqrt(c_window[1]) <= np.sqrt(c_window[1] / 2 + R_Y):
        raise ValueError("need c_b < Y_max and sqrt(T/(T+1)) - sqrt(c_b) > sqrt(c_b/2 + R_Y)")
    fibre = lambda z: _x34_fibre(complex(z), p, eta, T, c_window, R_Y, Y_max, centre, n)
    seg, w_seg = _segment(R, 2 * eta, 12)
    seg = seg.copy()
    seg[0] = 1e-13 * R
    cir, w_cir = _circle(R, 2 * eta, 12)
    segment = sum(w * fibre(z) for z, w in zip(seg, w_seg))
    circle = sum(w * fibre(z) for z, w in zip(cir, w_cir)) / (np.exp(4j * pi * eta) - 1)
    crossing = 2 * (1 - centre) * R_Y
    return {"segment": complex(segment), "circle_over_factor": complex(circle),
            "difference": float(abs(segment - circle)),
            "contains_crossing": bool(c_window[0] < crossing < c_window[1])}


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
