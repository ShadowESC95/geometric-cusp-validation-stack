"""From the contour of GATE_6_CONTOUR to the keyhole chain, as a homology (GATE_6_GLOBAL section 7,
Proposition H).

The three steps, for spacelike diagonals:

1. Shrink the field of the contour pointwise, V -> sigma(x) V with 0 < sigma <= 1 and |sigma V| <= v_max.
   Each point stays in the family x + i lambda V(x), 0 < lambda <= 1, which meets no cone off the edges
   (the argument of CUSP_LOCAL_MODEL Theorem 13.3 at eps = 0).
2. The straight homotopy U_t = (1 - t) sigma V + t W to a null field W = h p1, p1 = x2 - x1. Since p1 is
   null, x0i^2(x + i W) = x0i^2 + i h a_i with a_i = 2 p1.(x - x_i): no real shift, and W is admissible
   when h a_i < 0 at the zero of x0i^2 on the line x + s p1. For spacelike diagonals the zeros that need
   h > 0 and those that need h < 0 are never interleaved, and coincide only on the edges. Along the
   homotopy the imaginary part of each invariant at the zero of its real part is (1 - t) times that of
   the shrunk contour plus t h a_i, both non-positive, as long as the zero moves by less than half the
   gap to the nearest zero of the other sign.
3. Closing the alpha contour slice by slice (the "two edges" theorem): at fixed (beta, y_perp) the line
   alpha + i h(alpha) passes below the zeros that need h < 0 and above the others, so it closes onto
   the keyholes.

The functions below check steps 2 and 3 numerically: `null_field`, `homotopy_margin`, `survey` and
`alpha_only_slice`. They are a survey, not a certificate. Near the hyperplanes a_i = 0 (the null lines
L12 = x1 + R p1, L3 = x3 + R p1, L4 = x4 + R p1 through the cusps) the half-gap argument fails, h is
discontinuous, and the end chain x + i W lies on the cones, since x_i + C p1 is inside the cone of x_i.
"""
from __future__ import annotations

import numpy as np

from . import feynman_contour as fc


def line_zeros(contour: fc.Contour, x0, p1=None):
    """On the line x0 + s p1: the invariants at x0, their coefficients a_i in s, the zeros s_i, and the
    sign that h must have at each zero (h a_i < 0)."""
    p1 = contour.p[0] if p1 is None else p1
    X = contour.invariants(x0)
    a = np.array([2 * fc.mdot(p1, x0 - xi) for xi in contour.x])
    nonzero = a != 0                                    # exact: a relative cut-off would flip the sign of h
    s = np.where(nonzero, -X / np.where(nonzero, a, 1.0), np.nan)
    return X, a, s, -np.sign(a)


def null_field(contour: fc.Contour, x0, h0: float = 1e-6, width: float = 0.05):
    """h(x0) of the null field W = h p1, and the gap between the zeros that need opposite signs (the
    distance, along the line, between the two groups). h changes sign once, at the midpoint of the two
    groups. Returns (h, gap, consistent); consistent is False if the groups are interleaved."""
    X, a, s, need = line_zeros(contour, x0)
    ok = ~np.isnan(s)
    plus, minus = s[ok & (need > 0)], s[ok & (need < 0)]
    if len(minus) == 0:
        return (h0 if len(plus) else 0.0), np.inf, True
    if len(plus) == 0:
        return -h0, np.inf, True
    if plus.max() < minus.min():
        star = 0.5 * (plus.max() + minus.min())
        return h0 * np.tanh(star / width), minus.min() - plus.max(), True
    if minus.max() < plus.min():
        star = 0.5 * (minus.max() + plus.min())
        return -h0 * np.tanh(star / width), plus.min() - minus.max(), True
    return np.nan, -1.0, False


def _shrink(contour: fc.Contour, x, v_max: float):
    v = contour.field(x)
    norm = np.linalg.norm(v)
    return v if norm <= v_max else v * (v_max / norm)


def homotopy_margin(contour: fc.Contour, x, i: int, ts=np.linspace(0, 1, 11), v_max: float = 1e-6,
                    h0: float = 1e-6, width: float = 0.05) -> dict:
    """At a point x on the cone of x_i: along U_t = (1 - t) sigma V + t W, follow the zero of the real part
    of x0i^2 on the line x + s p1 (Newton), and return the smallest -Im/scale there (positive: no zero)
    and the largest shift of that zero against half the gap (below 1: h keeps its sign)."""
    p1 = contour.p[0]
    a = 2 * fc.mdot(p1, x - contour.x[i])

    def U(xp, t):
        return (1 - t) * _shrink(contour, xp, v_max) + t * null_field(contour, xp, h0, width)[0] * p1

    def value(xp, t):
        z = xp + 1j * U(xp, t) - contour.x[i]
        return fc.mdot(z, z)

    h, gap, ok = null_field(contour, x, h0, width)
    if not ok:
        return {"margin": np.nan, "shift_over_half_gap": np.nan, "consistent": False}
    scale = max(abs(h * a), abs(2 * fc.mdot(_shrink(contour, x, v_max), x - contour.x[i])), 1e-300)
    margin, ratio, converged = np.inf, 0.0, True
    for t in ts:
        s = 0.0
        for _ in range(30):                              # Newton on the real part along the null line
            step = value(x + s * p1, t).real / a
            s -= step
            if abs(step) <= 1e-15 * (1 + abs(s)):
                break
        else:
            converged = False
        margin = min(margin, -value(x + s * p1, t).imag / scale)
        if np.isfinite(gap):
            ratio = max(ratio, abs(s) / (0.5 * gap))
    return {"margin": float(margin), "shift_over_half_gap": float(ratio), "consistent": True,
            "converged": converged}


def survey(contour: fc.Contour, n: int = 200, seed: int = 0, scales=(0.2, 0.6, 1.5, 4.0, 12.0, 40.0),
           ts=np.linspace(0, 1, 11)) -> dict:
    """Random points on the four cones (out to the far zone): the null field's consistency and strict
    admissibility, and the homotopy's margin and shift. Spacelike diagonals expected."""
    rng = np.random.default_rng(seed)
    p1 = contour.p[0]
    rows, inconsistent = [], 0
    for i in range(4):
        for _ in range(n):
            while True:
                x0 = contour.centre + rng.normal(size=4) * rng.choice(scales)
                X, a, s, need = line_zeros(contour, x0)
                if np.isfinite(s[i]):
                    break
            x = x0 + s[i] * p1
            h, gap, ok = null_field(contour, x)
            if not ok:
                inconsistent += 1
                continue
            m = homotopy_margin(contour, x, i, ts)
            rows.append((-h * a[i], m["margin"], m["shift_over_half_gap"], contour.distance_to_edges(x)))
    rows = np.array(rows)
    return {"points": int(len(rows)), "inconsistent": int(inconsistent),
            "min_admissibility": float(rows[:, 0].min()), "min_margin": float(rows[:, 1].min()),
            "max_shift_over_half_gap": float(rows[:, 2].max()), "min_distance_to_edges": float(rows[:, 3].min())}


def alpha_only_slice(f, beta: float, rho: float, kappa: float, s: float = -1.0, t: float = -1.7,
                     h0: float = 0.05, width: float = 0.3) -> complex:
    """Step 3 at one slice: the integral of F(z)/(x01^2 x02^2 x03^2 x04^2) along alpha + i h(alpha), with h of
    the sign required at each zero, in the normalisation of `cusp_local.general_alpha_zeros` (no -i0).
    It equals the limit eps -> 0 of the real line with -i eps, which is the sum of keyholes."""
    from scipy.integrate import quad

    from . import cusp_local as cl

    zeros, coeff, const = cl.general_alpha_zeros(beta, rho, kappa, s, t, 0.0)
    z = {k: zeros[k].real for k in zeros}
    plus = [z[k] for k in z if coeff[k] < 0]
    minus = [z[k] for k in z if coeff[k] > 0]
    if plus and minus:
        if max(plus) < min(minus):
            star, sign = 0.5 * (max(plus) + min(minus)), 1.0
        elif max(minus) < min(plus):
            star, sign = 0.5 * (max(minus) + min(plus)), -1.0
        else:
            raise ValueError("the zeros that need opposite signs are interleaved")
        h = lambda u: sign * h0 * np.tanh((star - u) / width)
        dh = lambda u: -sign * h0 / width * (1 - np.tanh((star - u) / width) ** 2)
    else:
        sign = 1.0 if plus else -1.0
        star = 0.0
        h, dh = (lambda u: sign * h0), (lambda u: 0.0)
    g = lambda u: cl._general_integrand(f, u + 1j * h(u), coeff, const, s, t) * (1 + 1j * dh(u))
    edges = [-np.inf] + sorted(set(z.values()) | {star, 0.0}) + [np.inf]
    total = 0j
    for lo, hi in zip(edges[:-1], edges[1:]):
        total += quad(lambda u: g(u).real, lo, hi, limit=800, epsabs=0, epsrel=1e-11)[0]
        total += 1j * quad(lambda u: g(u).imag, lo, hi, limit=800, epsabs=0, epsrel=1e-11)[0]
    return complex(total)
