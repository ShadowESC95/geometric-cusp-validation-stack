"""From the contour of GATE_6_CONTOUR to the keyhole chain, as a homology (GATE_6_GLOBAL section 7,
Proposition H).

The three steps, for spacelike diagonals:

1. Shrink the field of the contour pointwise, V -> sigma(x) V with 0 < sigma <= 1 and |sigma V| <= v_max.
   Each point stays in the family x + i lambda V(x), 0 < lambda <= 1, which meets no cone off the edges
   (the argument of CUSP_LOCAL_MODEL Theorem 13.3 at eps = 0).
2. The straight homotopy U_t = (1 - t) sigma V + t W to a null field W = h p1, p1 = x2 - x1. Since p1 is
   null, x0i^2(x + i W) = x0i^2 + i h a_i with a_i = 2 p1.(x - x_i): no real shift, and W is admissible
   when h a_i < 0 at the zero of x0i^2 on the line x + s p1. For spacelike diagonals the zeros that need
   h > 0 and those that need h < 0 are never interleaved, and coincide only on the edges. h changes sign
   once, at the midpoint s* of the gap, and its amplitude is h0 min(1, dist(x, cusps)/delta1). At a zero
   of the real part the imaginary part is -2 (1 - t) b_i + t h a_i with b_i = -sigma V.(x - x_i) >= 0;
   where h a_i > 0 (the "wrong side") the sign change lies between x and the zero, so
   |h a_i| <= (h0/w) |x0i^2| (Lemma H1), and the margin (M) (h0/w) K_i <= b_i, with
   K_i = |sigma^2 V^2| + 2 |h| |sigma V.p1|, keeps it negative (Lemma H2). Without the cutoff (M) fails
   within about 2 h0^2/w of x3 and x4 along L3 and L4, and the homotopy has a genuine zero there
   (`cusp_line_probe`, at 80 digits).
3. Closing the alpha contour slice by slice (the "two edges" theorem): at fixed (beta, y_perp) the line
   alpha + i h(alpha) passes below the zeros that need h < 0 and above the others, so it closes onto
   the keyholes.

The functions below check steps 2 and 3 numerically: `null_field`, `homotopy_margin`, `survey` and
`alpha_only_slice`. They are a survey, not a certificate. h is continuous except on the null lines
L12 = x1 + R p1, L3 = x3 + R p1, L4 = x4 + R p1 through the cusps, where it jumps, and on these lines
the end chain x + i W lies on the cones, since x_i + C p1 is inside the cone of x_i.
"""
from __future__ import annotations

import numpy as np

from . import feynman_contour as fc

DELTA1 = 0.02          # the null field's amplitude is h0 min(1, dist(x, cusps)/DELTA1)


def line_zeros(contour: fc.Contour, x0, p1=None):
    """On the line x0 + s p1: the invariants at x0, their coefficients a_i in s, the zeros s_i, and the
    sign that h must have at each zero (h a_i < 0)."""
    p1 = contour.p[0] if p1 is None else p1
    X = contour.invariants(x0)
    a = np.array([2 * fc.mdot(p1, x0 - xi) for xi in contour.x])
    nonzero = a != 0                                    # exact: a relative cut-off would flip the sign of h
    s = np.where(nonzero, -X / np.where(nonzero, a, 1.0), np.nan)
    return X, a, s, -np.sign(a)


def null_field(contour: fc.Contour, x0, h0: float = 1e-6, width: float = 0.05, delta1=DELTA1):
    """h(x0) of the null field W = h p1, and the gap between the zeros that need opposite signs (the
    distance, along the line, between the two groups). h changes sign once, at the midpoint of the two
    groups; its amplitude is h0 min(1, dist(x0, cusps)/delta1) (no cutoff if delta1 is None).
    Returns (h, gap, consistent); consistent is False if the groups are interleaved."""
    X, a, s, need = line_zeros(contour, x0)
    ok = ~np.isnan(s)
    plus, minus = s[ok & (need > 0)], s[ok & (need < 0)]
    amp = h0 if delta1 is None else h0 * min(1.0, min(np.linalg.norm(x0 - xi) for xi in contour.x) / delta1)
    if len(minus) == 0:
        return (amp if len(plus) else 0.0), np.inf, True
    if len(plus) == 0:
        return -amp, np.inf, True
    if plus.max() < minus.min():
        star = 0.5 * (plus.max() + minus.min())
        return amp * np.tanh(star / width), minus.min() - plus.max(), True
    if minus.max() < plus.min():
        star = 0.5 * (minus.max() + plus.min())
        return -amp * np.tanh(star / width), plus.min() - minus.max(), True
    return np.nan, -1.0, False


def _shrink(contour: fc.Contour, x, v_max: float):
    v = contour.field(x)
    norm = np.linalg.norm(v)
    return v if norm <= v_max else v * (v_max / norm)


def homotopy_margin(contour: fc.Contour, x, i: int, ts=np.linspace(0, 1, 11), v_max: float = 1e-6,
                    h0: float = 1e-6, width: float = 0.05, delta1=DELTA1) -> dict:
    """At a point x on the cone of x_i: along U_t = (1 - t) sigma V + t W, follow the zero of the real part
    of x0i^2 on the line x + s p1 (Newton), and return the smallest -Im/scale there (positive: no zero)
    and the largest shift of that zero against half the gap (below 1: h keeps its sign)."""
    p1 = contour.p[0]
    a = 2 * fc.mdot(p1, x - contour.x[i])

    def U(xp, t):
        return (1 - t) * _shrink(contour, xp, v_max) + t * null_field(contour, xp, h0, width, delta1)[0] * p1

    def value(xp, t):
        z = xp + 1j * U(xp, t) - contour.x[i]
        return fc.mdot(z, z)

    h, gap, ok = null_field(contour, x, h0, width, delta1)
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
           ts=np.linspace(0, 1, 11), delta1=DELTA1) -> dict:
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
            h, gap, ok = null_field(contour, x, delta1=delta1)
            if not ok:
                inconsistent += 1
                continue
            m = homotopy_margin(contour, x, i, ts, delta1=delta1)
            rows.append((-h * a[i], m["margin"], m["shift_over_half_gap"], contour.distance_to_edges(x)))
    rows = np.array(rows)
    return {"points": int(len(rows)), "inconsistent": int(inconsistent),
            "min_admissibility": float(rows[:, 0].min()), "min_margin": float(rows[:, 1].min()),
            "max_shift_over_half_gap": float(rows[:, 2].max()), "min_distance_to_edges": float(rows[:, 3].min())}


def margin(contour: fc.Contour, x, i: int, v_max: float = 1e-6, h0: float = 1e-6, width: float = 0.05,
           delta1=DELTA1) -> dict:
    """The margin (M) of Lemma H2 at x for the cone of x_i: ratio = (h0/w) K_i / b_i with
    K_i = |sigma^2 V^2| + 2 |h| |sigma V.p1| and b_i = -sigma V.(x - x_i) (at most 1 is needed where
    h a_i > 0 and |x0i^2| <= K_i). Also whether x is on the wrong side for i (h a_i > 0)."""
    p1 = contour.p[0]
    V = contour.field(x)
    norm = np.linalg.norm(V)
    sig = 1.0 if norm <= v_max else v_max / norm
    h = null_field(contour, x, h0, width, delta1)[0]
    n = x - contour.x[i]
    K = sig ** 2 * abs(fc.mdot(V, V)) + 2 * sig * abs(h) * abs(fc.mdot(V, p1))
    b = -sig * fc.mdot(V, n)
    return {"ratio": (h0 / width) * K / b if b > 0 else np.inf, "wrong_side": bool(h * 2 * fc.mdot(p1, n) > 0),
            "K": K, "b": b, "invariant": fc.mdot(n, n)}


def margin_constants(contour: fc.Contour, h0: float = 1e-6, width: float = 0.05) -> dict:
    """The constants of the proof of Lemma H2 in the inner zone: C1 = max |p_k.p1|, B1_j = the largest
    |y.p1|/sqrt(rho) over transverse y of the frame j (zero for the frames of x1 and x2, which contain p1),
    theta of GATE_6_CONTOUR Lemma 6, and E = 6 (h0/w)^2 max_j (512 kappa C1^2/|D_j| + 8 nu B1_j^2): (M) holds
    wherever B >= E h^2, B = sum_j m_j (kappa |D_j| Psi_j/2 + nu rho_j)."""
    p1 = contour.p[0]
    C1 = max(abs(fc.mdot(pk, p1)) for pk in contour.p)
    worst, B1s = 0.0, []
    for j in range(4):
        pm, pp = contour.p[(j - 1) % 4], contour.p[j]
        D = 2 * fc.mdot(pm, pp)
        basis = []
        for seed in np.eye(4):                      # Minkowski-orthonormal basis of the transverse plane
            v = seed - 2 * fc.mdot(seed, pp) / D * pm - 2 * fc.mdot(seed, pm) / D * pp
            for e in basis:
                v = v + fc.mdot(v, e) * e
            if -fc.mdot(v, v) > 1e-12:
                basis.append(v / np.sqrt(-fc.mdot(v, v)))
            if len(basis) == 2:
                break
        B1 = float(np.hypot(fc.mdot(basis[0], p1), fc.mdot(basis[1], p1)))
        B1s.append(B1)
        worst = max(worst, 512 * contour.kappa * C1 ** 2 / abs(D) + 8 * contour.nu * B1 ** 2)
    E = 6 * (h0 / width) ** 2 * worst
    return {"C1": float(C1), "B1": B1s, "theta": float(fc.theta_constant(contour)), "E": float(E),
            "E_h0_squared": float(E * h0 ** 2)}


def wrong_side_check(contour: fc.Contour, n: int = 5000, seed: int = 0, h0: float = 1e-6,
                     width: float = 0.05, delta1=DELTA1) -> dict:
    """Lemma H1 on random points: where h a_i > 0, |h a_i| <= (h0/w) |x0i^2| and |a_i| gap <= 2 |x0i^2|."""
    rng = np.random.default_rng(seed)
    pairs = violations = 0
    for _ in range(n):
        x = contour.centre + rng.normal(size=4) * rng.choice([0.3, 1.0, 3.0, 10.0])
        X, a, s, need = line_zeros(contour, x)
        h, gap, ok = null_field(contour, x, h0, width, delta1)
        for i in range(4):
            if ok and h * a[i] > 0:
                pairs += 1
                if (abs(h * a[i]) > (h0 / width) * abs(X[i]) * (1 + 1e-9)
                        or abs(a[i]) * gap > 2 * abs(X[i]) * (1 + 1e-9)):
                    violations += 1
    return {"pairs": pairs, "violations": violations}


def margin_survey(contour: fc.Contour, n: int = 300, seed: int = 0, delta1=DELTA1) -> dict:
    """The margin (M) on points of each cone (moved onto it along pbar), in four families: near the null
    line through the cusp along p1 (L12 for the cones of x1 and x2, L3, L4; there also slightly off the
    cone, where the wrong side occurs), near the two edges at x_i, near the cusps, and generic points out
    to the far zone. Returns the largest ratio per family, and on the points that are on the wrong side."""
    rng = np.random.default_rng(seed)
    p1 = contour.p[0]
    pbar = np.array([p1[0], -p1[1], -p1[2], -p1[3]]) / (2 * fc.mdot(p1, np.array([p1[0], -p1[1], -p1[2], -p1[3]])))
    line_base = {0: contour.x[0], 1: contour.x[0], 2: contour.x[2], 3: contour.x[3]}

    def onto(base, i):
        nb = base - contour.x[i]
        c = 2 * fc.mdot(pbar, nb)
        return None if c == 0 else base - (fc.mdot(nb, nb) / c) * pbar

    out = {}
    for i in range(4):
        fams = {"lines": [], "edges": [], "cusps": [], "generic": []}
        for _ in range(n):
            e = np.array([0.0, *rng.normal(size=2), 0.0])
            e -= fc.mdot(e, p1) / fc.mdot(pbar, p1) * pbar          # transverse to p1 and pbar
            e /= np.linalg.norm(e)
            lam = rng.choice([-1, 1]) * 10 ** rng.uniform(-6, 1)
            y = onto(line_base[i] + lam * p1 + 10 ** rng.uniform(-7, -2) * e, i)
            fams["lines"] += [y, None if y is None else y + 10 ** rng.uniform(-12, -8) * rng.normal(size=4)]
            j = rng.choice([(i - 1) % 4, i])
            fams["edges"].append(onto(contour.x[j] + rng.uniform(0.001, 0.999) * contour.p[j]
                                      + 10 ** rng.uniform(-7, -2) * rng.normal(size=4), i))
            j = rng.choice([(i - 1) % 4, i, (i + 1) % 4])
            fams["cusps"].append(onto(contour.x[j] + 10 ** rng.uniform(-6, -1) * rng.normal(size=4), i))
            fams["generic"].append(onto(contour.centre + rng.normal(size=4) * rng.choice([0.3, 1, 3, 10, 30]), i))
        for name, pts in fams.items():
            worst = worst_wrong = 0.0
            wrong = inadmissible = 0
            for x in pts:
                if x is None:
                    continue
                m = margin(contour, x, i, delta1=delta1)
                if m["b"] <= 0 and contour.distance_to_edges(x) > 1e-9:
                    inadmissible += 1                    # b_i <= 0 off the edges: the field itself fails
                if np.isfinite(m["ratio"]):
                    worst = max(worst, m["ratio"])
                    if m["wrong_side"]:
                        wrong += 1
                        worst_wrong = max(worst_wrong, m["ratio"])
            out[(i + 1, name)] = {"max_ratio": worst, "wrong_side": wrong, "max_ratio_wrong_side": worst_wrong,
                                  "inadmissible": inadmissible}
    return out


class _HighPrecisionSquare:
    """The square of `feynman_contour` (any region), its inner field and the spacelike null field at `dps` digits,
    for the microscopic neighbourhood of a cusp, where float64 cannot resolve the invariants."""

    def __init__(self, contour: fc.Contour, dps: int = 80):
        import mpmath as mp

        self.mp = mp
        mp.mp.dps = dps
        c, sn = mp.cos(mp.mpf(repr(contour.angle))), mp.sin(mp.mpf(repr(contour.angle)))
        one = mp.mpf(1)
        squares = {"--": [[one, 0, 0, one], [-one, -sn, 0, -c], [one, 0, 0, -one], [-one, sn, 0, c]],
                   "+-": [[one, 0, 0, one], [one, 0, 0, -one], [-one, -sn, 0, -c], [-one, sn, 0, c]],
                   "-+": [[-one, sn, 0, c], [one, 0, 0, one], [one, 0, 0, -one], [-one, -sn, 0, -c]]}
        self.P = squares[contour.region]
        self.X = [[mp.mpf(0)] * 4]
        for k in range(3):
            self.X.append([a + b for a, b in zip(self.X[-1], self.P[k])])
        self.kappa, self.nu = mp.mpf(repr(contour.kappa)), mp.mpf(repr(contour.nu))
        self.delta0 = mp.mpf(repr(contour.delta0))
        self.centre = [sum(x[k] for x in self.X) / 4 for k in range(4)]
        self.radius = mp.mpf(repr(contour.radius))

    def dot(self, a, b):
        return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]

    def frame_at(self, phi, a="0.37"):
        """A null pbar with p1.pbar = 1/2, not along an edge, and a unit vector e orthogonal to p1, pbar:
        pbar = q + a e1 + a^2 p1 with q = (1, 0, 0, -1)/4, e1 = (0, cos phi, sin phi, 0), e = e1 rotated."""
        mp = self.mp
        phi, a = mp.mpf(phi), mp.mpf(a)
        e1 = [0, mp.cos(phi), mp.sin(phi), 0]
        e = [0, -mp.sin(phi), mp.cos(phi), 0]
        q = [mp.mpf(1) / 4, 0, 0, -mp.mpf(1) / 4]
        return self.lin((1, q), (a, e1), (a * a, self.P[0])), e

    def lin(self, *terms):
        return [sum(c * v[k] for c, v in terms) for k in range(4)]

    def field(self, x):
        mp = self.mp
        assert mp.sqrt(sum((a - b) ** 2 for a, b in zip(x, self.centre))) < self.radius
        inv = [self.dot(self.lin((1, x), (-1, xi)), self.lin((1, x), (-1, xi))) for xi in self.X]
        v = [mp.mpf(0)] * 4
        for j in range(4):
            u = min(max(abs(inv[(j + 2) % 4]) / self.delta0 - 1, 0), 1)
            m = u * u * (3 - 2 * u)
            if m == 0:
                continue
            pm, pp = self.P[(j - 1) % 4], self.P[j]
            D = 2 * self.dot(pm, pp)
            y = self.lin((1, x), (-1, self.X[j]))
            al, be = 2 * self.dot(y, pp) / D, 2 * self.dot(y, pm) / D
            yp = self.lin((1, y), (-al, pm), (-be, pp))
            gb = ga = mp.mpf(0)
            for (nb, na), off in (((-1, 0), 0), ((0, 1), 0), ((1, -1), -1)):
                tv = max(nb * be + na * al + off, 0)
                d = tv * tv if tv <= 1 else 2 * tv - 1
                gb, ga = gb + d * nb, ga + d * na
            vj = self.lin((-mp.sign(D) * self.kappa * gb, pm), (-mp.sign(D) * self.kappa * ga, pp), (self.nu, yp))
            v = self.lin((1, v), (m, vj))
        return v

    def h(self, x, h0, w, delta1):
        mp = self.mp
        p1 = self.P[0]
        n = [self.lin((1, x), (-1, xi)) for xi in self.X]
        a = [2 * self.dot(p1, ni) for ni in n]
        s = [(-self.dot(ni, ni) / ai) if ai != 0 else None for ni, ai in zip(n, a)]
        plus = [s[i] for i in range(4) if s[i] is not None and a[i] < 0]
        minus = [s[i] for i in range(4) if s[i] is not None and a[i] > 0]
        amp = h0
        if delta1 is not None:
            amp = h0 * min(1, min(mp.sqrt(sum(q * q for q in ni)) for ni in n) / delta1)
        if not minus:
            return amp if plus else mp.mpf(0)
        if not plus:
            return -amp
        if max(plus) < min(minus):
            return amp * mp.tanh((max(plus) + min(minus)) / 2 / w)
        if max(minus) < min(plus):
            return -amp * mp.tanh((max(minus) + min(plus)) / 2 / w)
        raise ValueError("interleaved")

    def displaced(self, x, i, t, h0, w, delta1):
        V = self.field(x)
        h = self.h(x, h0, w, delta1)
        U = self.lin((1 - t, V), (t * h, self.P[0]))
        d = [xx + 1j * u - xi for xx, u, xi in zip(x, U, self.X[i])]
        return d[0] ** 2 - d[1] ** 2 - d[2] ** 2 - d[3] ** 2, V, h


def cusp_line_probe(contour: fc.Contour, lam: str = "1e-12", t: str = "0.5", delta1=None, h0: str = "1e-6",
                    width: str = "0.05", dps: int = 80, phi: str = "0.7") -> dict:
    """Near x3, on the wrong side for the cone of x3: points x = x3 + lam p1 + mu pbar + z e. Solve the
    displaced x03^2(t) = 0 by the fixed point Im = 0 -> mu, Re = 0 -> z, starting where the zero of x03^2
    on the line through x is far (h of full size). Without the cutoff (delta1 None) this converges to a
    genuine zero for lam below about 2 h0^2/w; returns |Q| against the scale of its terms."""
    S = _HighPrecisionSquare(contour, dps)
    mp = S.mp
    lam, t, h0, w = mp.mpf(lam), mp.mpf(t), mp.mpf(h0), mp.mpf(width)
    d1 = None if delta1 is None else mp.mpf(repr(delta1))
    p1 = S.P[0]
    pbar, e = S.frame_at(phi)
    mu, z = mp.mpf("1e-30"), lam * mp.mpf("1e-2")
    found = False
    for _ in range(400):
        x = S.lin((1, S.X[2]), (lam, p1), (mu, pbar), (z, e))
        Q, V, h = S.displaced(x, 2, t, h0, w, d1)
        if h <= 0:
            break
        n = S.lin((1, x), (-1, S.X[2]))
        mu_new = -2 * (1 - t) * S.dot(V, n) / (t * h)
        U = S.lin((1 - t, V), (t * h, p1))
        z2 = lam * mu_new - S.dot(U, U)
        if z2 <= 0:
            break
        z_new = mp.sqrt(z2)
        done = abs(mu_new - mu) <= abs(mu) * mp.mpf(10) ** (-dps // 2) and abs(z_new - z) <= z * mp.mpf(10) ** (-dps // 2)
        mu, z = mu_new, z_new
        if done:
            found = True
            break
    x = S.lin((1, S.X[2]), (lam, p1), (mu, pbar), (z, e))
    Q, V, h = S.displaced(x, 2, t, h0, w, d1)
    n = S.lin((1, x), (-1, S.X[2]))
    scale = abs(2 * (1 - t) * S.dot(V, n)) + abs(t * h * 2 * S.dot(p1, n)) + abs(S.dot(n, n))
    return {"found": found, "abs_Q": float(abs(Q)), "relative": float(abs(Q) / scale) if scale else float("inf"),
            "mu": float(mu), "z": float(z), "h": float(h), "wrong_side": bool(h * 2 * S.dot(p1, n) > 0)}


def cusp_line_scan(contour: fc.Contour, cusp: int, cone: int, lams, mus, ts, delta1=None, phis=("0.7", "2.2"),
                   h0: str = "1e-6", width: str = "0.05", dps: int = 60) -> dict:
    """On the zero set of Re x0i^2(t) near the cusp, close to the line x_cusp + R p1 (x_cusp - x_i along p1):
    the largest Im/scale over a grid (positive means a zero of the displaced invariant nearby). The real
    part is solved for z^2 by fixed point from several seeds, so that both branches are found (h small
    near the zero on the line, and h of full size when that zero is far)."""
    S = _HighPrecisionSquare(contour, dps)
    mp = S.mp
    h0, w = mp.mpf(h0), mp.mpf(width)
    d1 = None if delta1 is None else mp.mpf(repr(delta1))
    p1 = S.P[0]
    off = S.dot(S.frame_at("0.7")[0], S.lin((1, S.X[cusp]), (-1, S.X[cone]))) * 2
    best, at, count = -mp.inf, None, 0
    for lam in map(mp.mpf, lams):
        for mu in map(mp.mpf, mus):
            for phi in phis:
                pbar, e = S.frame_at(phi)
                for t in map(mp.mpf, ts):
                    roots = set()
                    for k in [None] + list(range(-40, -8, 2)):
                        z2 = (lam + off) * mu + (0 if k is None else mp.mpf(10) ** k)
                        ok = False
                        for _ in range(60):
                            if z2 <= 0:
                                break
                            x = S.lin((1, S.X[cusp]), (lam, p1), (mu, pbar), (mp.sqrt(z2), e))
                            try:
                                Q, V, h = S.displaced(x, cone, t, h0, w, d1)
                            except ValueError:          # groups equal to the last digits: on a closing edge
                                break
                            U = S.lin((1 - t, V), (t * h, p1))
                            new = (lam + off) * mu - S.dot(U, U)
                            if abs(new - z2) <= abs(z2) * mp.mpf(10) ** (-dps + 15):
                                z2, ok = new, True
                                break
                            z2 = new
                        if not ok or z2 <= 0 or mp.nstr(z2, 8) in roots:
                            continue
                        roots.add(mp.nstr(z2, 8))
                        x = S.lin((1, S.X[cusp]), (lam, p1), (mu, pbar), (mp.sqrt(z2), e))
                        Q, V, h = S.displaced(x, cone, t, h0, w, d1)
                        n = S.lin((1, x), (-1, S.X[cone]))
                        scale = abs(2 * (1 - t) * S.dot(V, n)) + abs(t * h * 2 * S.dot(p1, n)) + mp.mpf(10) ** -300
                        count += 1
                        if Q.imag / scale > best:
                            best, at = Q.imag / scale, {"lam": float(lam), "mu": float(mu), "t": float(t),
                                                        "h": float(h), "wrong_side": bool(h * 2 * S.dot(p1, n) > 0)}
    return {"max_im_over_scale": float(best), "at": at, "points": count}


def timelike_rotated_zeros(beta: float, r: float, theta: float, T: float, nu: float, mass2: float = 0.0) -> dict:
    """Timelike slice (cusp_local normalisation s = 1, t = -T, 0 < T < 1) over the base rotated in the
    transverse plane, y -> (1 + i nu) y. The invariants are a_i alpha + C_i with
    w = alpha beta - rho, u1 = w + beta, u3 = w - alpha, u4 = alpha (beta - T) - T (1 - beta) - rho + c kappa,
    c = 2 sqrt(T (1 - T)), rho = r^2, kappa = r cos(theta). Returns, per invariant, a_i, C_i, the real part r_i
    of its zero in alpha, the sign sigma_i = -sign(a_i) that h must have there, and the margin
    m_i = -Im C_i / |a_i| the rotation already gives (the contour alpha + i h(alpha) separates the zero
    correctly when sigma_i h(r_i) > -m_i). With mass2 = M^2 > 0 all four propagators get the mass M: C_i -> C_i - M^2
    (the sign of the documents, x0i^2 - M^2)."""
    c = 2 * np.sqrt(T * (1 - T))
    rc = ((1 + 1j * nu) * r) ** 2
    kc = (1 + 1j * nu) * r * np.cos(theta)
    a = {"w": beta, "u1": beta, "u3": beta - 1, "u4": beta - T}
    C = {"w": -rc - mass2, "u1": -rc + beta - mass2, "u3": -rc - mass2, "u4": -T * (1 - beta) - rc + c * kc - mass2}
    return {k: {"a": a[k], "C": C[k], "zero": -C[k] / a[k], "r": -C[k].real / a[k], "sigma": -np.sign(a[k]),
                "m": -C[k].imag / abs(a[k])} for k in a if a[k] != 0}


def timelike_required_slope(beta: float, r: float, theta: float, T: float, nu: float, mass2: float = 0.0) -> float:
    """The least slope of any h on the slice: for zeros i, j of opposite need, sigma_i h must go from above
    -m_i at r_i to below m_j at r_j, a change of at least -(m_i + m_j) over |r_i - r_j|."""
    d = list(timelike_rotated_zeros(beta, r, theta, T, nu, mass2).values())
    S = 0.0
    for a in range(len(d)):
        for b in range(a + 1, len(d)):
            if d[a]["sigma"] != d[b]["sigma"] and d[a]["m"] + d[b]["m"] < 0:
                S = max(S, -(d[a]["m"] + d[b]["m"]) / max(abs(d[a]["r"] - d[b]["r"]), 1e-300))
    return S


def timelike_chord_coincidences(T: float, nu: float, mass2: float = 0.0, rays: int = 96, steps: int = 600,
                                betas34=(0.75, 0.8, 0.9, 0.97), betas41=(0.05, 0.3, 0.6, 0.7)) -> int:
    """On rays in the normal planes of the chords of (3,4) (beta > T) and (4,1) (beta < T), the number of points
    where the real parts of the zeros of the chord pair coincide with their imaginary margins in the wrong order
    (no graph alpha + i h(alpha) separates them there), for a constant rotation nu and a uniform mass M^2. Exactly,
    (beta-T)(1-beta) Delta_34 = (1-T)(|y-y_c|^2 + M^2) and beta(beta-T) Delta_41 = T(|y-y_c'|^2 + M^2) at nu = 0, so
    with the rotation the coincidences exist only if M^2 < nu^2 T(1-T)/(1-nu^2)."""
    from scipy.optimize import brentq

    count = 0
    chords = [(b, ("u3", "u4"), np.sqrt(T / (1 - T)) * (1 - b)) for b in betas34 if b > T] + \
             [(b, ("u1", "u4"), b * np.sqrt((1 - T) / T)) for b in betas41 if b < T]
    for beta, pair, rc in chords:
        for phi in np.linspace(0, 2 * np.pi, rays, endpoint=False):
            def at(s):
                x, y = rc + s * np.cos(phi), s * np.sin(phi)
                return timelike_rotated_zeros(beta, np.hypot(x, y), np.arctan2(y, x), T, nu, mass2)
            diff = lambda s: at(s)[pair[1]]["r"] - at(s)[pair[0]]["r"]
            ss = np.geomspace(1e-6, 0.2, steps)
            vals = [diff(v) for v in ss]
            for k in range(steps - 1):
                if np.sign(vals[k]) != np.sign(vals[k + 1]):
                    d = at(brentq(diff, ss[k], ss[k + 1], xtol=1e-15))
                    if -(d[pair[0]]["m"] + d[pair[1]]["m"]) > 0:
                        count += 1
    return count


def timelike_slice_envelope(beta: float, r: float, theta: float, T: float, nu: float, h0: float = 1e-6,
                            width: float = 0.05):
    """The McShane envelope on one timelike slice (cusp-local form, rotated base): lower bounds
    l_i = -m_i + tau_i where h must be positive (sigma_i = +1), upper bounds u_k = m_k - tau_k where it must be
    negative, with the strictness tau_i = h0 tanh(gap_i/w) + max(m_i, 0)/2 (the second term keeps the end chain
    strict where the rotation alone separates two zeros whose real parts coincide); h(alpha) =
    max_i (l_i - L |alpha - r_i|), clipped, L the least slope the pairs need (at least 2 h0/w). Returns
    (h, data) with data the output of `timelike_rotated_zeros` plus tau."""
    d = timelike_rotated_zeros(beta, r, theta, T, nu)
    zs = list(d.values())
    for z in zs:
        opp = [abs(z["r"] - u["r"]) for u in zs if u["sigma"] != z["sigma"]]
        z["tau"] = h0 * np.tanh((min(opp) if opp else np.inf) / width) + max(z["m"], 0.0) / 2
    L = 2 * h0 / width
    for z in zs:
        for u in zs:
            if z["sigma"] > 0 > u["sigma"]:
                L = max(L, 2 * ((-z["m"] + z["tau"]) - (u["m"] - u["tau"])) / max(abs(z["r"] - u["r"]), 1e-300))
    lows = [(-z["m"] + z["tau"], z["r"]) for z in zs if z["sigma"] > 0]
    ups = [(z["m"] - z["tau"], z["r"]) for z in zs if z["sigma"] < 0]
    cap = h0 + max([abs(z["m"]) for z in zs] + [0.0])

    def h(alpha):
        if lows:
            v = max(l - L * abs(alpha - rr) for l, rr in lows)
        else:
            v = min(u + L * abs(alpha - rr) for u, rr in ups) if ups else 0.0
        return float(np.clip(v, -cap, cap))
    return h, d


def timelike_rotation(beta: float, r: float, theta: float, T: float, nu0: float = 0.05, delta_c: float = 0.2) -> float:
    """The rotation nu(b) of the transverse plane at the base point b = (beta, y), |y| = r, angle theta from y4:
    nu0 min(1, (d_c/delta_c)^2), with d_c the distance in (beta, y) to the chords of the closing edges (3,4) and
    (4,1) (from the base point of L4, (T, y4), to those of L3, (1, 0), and L12, (0, 0)). A constant rotation
    puts the zeros of x03^2 and x04^2 (or x01^2 and x04^2) in the wrong order at a distance of order nu from
    those chords, where the real parts coincide; switching it off quadratically there removes that."""
    def seg(p, a, b):
        t = np.clip(np.dot(p - a, b - a) / np.dot(b - a, b - a), 0.0, 1.0)
        return float(np.linalg.norm(p - (a + t * (b - a))))

    pt = np.array([beta, r * np.cos(theta), r * np.sin(theta)])
    L4 = np.array([T, np.sqrt(T * (1 - T)), 0.0])
    d = min(seg(pt, L4, np.array([1.0, 0.0, 0.0])), seg(pt, np.zeros(3), L4))
    return nu0 * min(1.0, (d / delta_c) ** 2)


def _strip_test(contour: fc.Contour):
    """Membership in the strips S_j^+- of GATE_6_CONTOUR Lemma 7, with the certificate's a1, rho1, b0."""
    cert = fc.certificate(contour)
    a1, rho1, b0 = cert["a1"], cert["rho1"], cert["b0"]

    def in_strip(x):
        for j in range(4):
            pm, pp, D, al, be, yp, rho = contour.frame(j, x)
            if rho <= rho1 and ((-a1 <= be <= 1 - b0 and abs(al) <= a1) or (-a1 <= -al <= 1 - b0 and abs(be) <= a1)):
                return True
        return False
    return in_strip


def _generic_null(contour: fc.Contour, a: float = 0.37):
    """A null vector n with p1.n = 1/2 that is not parallel to an edge: q + a e1 + a^2 p1 (q null, p1.q = 1/2,
    e1 a unit transverse vector). Projecting onto a cone along it does not slide along the edge (3,4), as the
    plain choice q (parallel to p3 for the default square) does."""
    from .lorentzian_edges import _transverse_basis

    p1 = contour.p[0]
    q = np.array([p1[0], -p1[1], -p1[2], -p1[3]])
    q = q / (2 * fc.mdot(p1, q))
    e1 = _transverse_basis(p1, q)[0]
    e1 = e1 / np.sqrt(-fc.mdot(e1, e1))
    return q + a * e1 + a * a * p1


def cusp_domination(contour: fc.Contour, j: int, ds=(1e-2, 1e-3, 1e-4, 1e-5, 1e-6), n: int = 1500,
                    seed: int = 13) -> dict:
    """Lemma H4 near the cusp x_j: the ratio |x0i^2 on Sigma_1| / |x0i^2 on Sigma| on points of the three cones
    through x_j (moved onto the cone along a generic null direction, then off it by 1e-3 d^2), at distance about d,
    for the cusp's own cone and the two adjacent ones separately. Returns per d the smallest ratio and its 5%
    quantile for each."""
    rng = np.random.default_rng(seed)
    p1 = contour.p[0]
    nbar = _generic_null(contour)
    out = {}
    for d in ds:
        own, adj = [], []
        for _ in range(n):
            i = rng.choice([(j - 1) % 4, j, (j + 1) % 4])
            w = rng.normal(size=4)
            base = contour.x[j] + d * w / np.linalg.norm(w)
            nb = base - contour.x[i]
            c = 2 * fc.mdot(nbar, nb)
            if c == 0:
                continue
            x = base - fc.mdot(nb, nb) / c * nbar
            if abs(np.linalg.norm(x - contour.x[j]) / d - 1) > 0.9:
                continue
            x = x + 1e-3 * d * d * rng.normal(size=4)
            q_contour = abs(contour.displaced_invariants(x)[0][i])
            h = null_field(contour, x)[0]
            q_end = abs(contour.invariants(x)[i] + 1j * h * 2 * fc.mdot(p1, x - contour.x[i]))
            (own if i == j else adj).append(q_end / q_contour)
        out[d] = {"own_min": float(np.min(own)), "own_q05": float(np.quantile(own, 0.05)),
                  "adjacent_min": float(np.min(adj)), "adjacent_q05": float(np.quantile(adj, 0.05))}
    return out


def timelike_cusp_scan(cusp: int, cone: int, lams, mus, ts, cusp_cutoff=None, phis=("0.7", "2.2"), dps: int = 60,
                       nu0: str = "1e-6", h0: str = "1e-6", width: str = "0.05", delta_c: str = "0.2") -> dict:
    """The timelike construction (region '+-') at high precision near a cusp: end field W = nu(b) y + h p1, with h the
    McShane envelope of the slice conditions (times the cusp cutoff if given). On the zero set of Re x0i^2(t) near
    the line x_cusp + R p1 (solved for z^2 by fixed point from several seeds), the largest Im/scale; positive means
    a zero of the displaced invariant nearby. As `cusp_line_scan` for the spacelike null field."""
    S = _HighPrecisionSquare(fc.Contour(region="+-"), dps)
    mp = S.mp
    dot, lin = S.dot, S.lin
    P1, P2, X2 = S.P[0], S.P[1], S.X[1]
    D = 2 * dot(P1, P2)
    NU0, H0, W, DC = mp.mpf(nu0), mp.mpf(h0), mp.mpf(width), mp.mpf(delta_c)
    cut = None if cusp_cutoff is None else mp.mpf(repr(cusp_cutoff))

    basis = []
    for k in range(4):
        seed = [mp.mpf(1) if m == k else mp.mpf(0) for m in range(4)]
        v = lin((1, seed), (-dot(seed, P2) / (D / 2), P1), (-dot(seed, P1) / (D / 2), P2))
        for e in basis:
            v = lin((1, v), (dot(v, e), e))
        if -dot(v, v) > mp.mpf("1e-12"):
            basis.append([c / mp.sqrt(-dot(v, v)) for c in v])
        if len(basis) == 2:
            break
    E1, E2 = basis

    def frame2(x):
        y = lin((1, x), (-1, X2))
        al, be = 2 * dot(y, P2) / D, 2 * dot(y, P1) / D
        yp = lin((1, y), (-al, P1), (-be, P2))
        return yp, -dot(yp, yp), [be, -dot(yp, E1), -dot(yp, E2)]

    B3, B4, B1 = frame2(S.X[2])[2], frame2(S.X[3])[2], frame2(S.X[0])[2]

    def seg(pt, a, b):
        ba = [q - r for q, r in zip(b, a)]
        t = min(max(sum((q - r) * u for q, r, u in zip(pt, a, ba)) / sum(u * u for u in ba), 0), 1)
        return mp.sqrt(sum((q - r - t * u) ** 2 for q, r, u in zip(pt, a, ba)))

    def end_field(x):
        yp, rho, b = frame2(x)
        nu = NU0 * min(1, (min(seg(b, B3, B4), seg(b, B4, B1)) / DC) ** 2)
        zs = []
        for i in range(4):
            n = lin((1, x), (-1, S.X[i]))
            a = 2 * dot(P1, n)
            if a != 0:
                zs.append(dict(s=-(dot(n, n) + nu * nu * rho) / a, sigma=-mp.sign(a), m=-2 * nu * dot(yp, n) / abs(a)))
        for z in zs:
            opp = [abs(z["s"] - u["s"]) for u in zs if u["sigma"] != z["sigma"]]
            z["tau"] = (H0 * mp.tanh(min(opp) / W) if opp else H0) + max(z["m"], 0) / 2
        L = 2 * H0 / W
        for z in zs:
            for u in zs:
                if z["sigma"] > 0 > u["sigma"]:
                    L = max(L, 2 * ((-z["m"] + z["tau"]) - (u["m"] - u["tau"])) / max(abs(z["s"] - u["s"]), mp.mpf(10) ** -200))
        lows = [(-z["m"] + z["tau"], z["s"]) for z in zs if z["sigma"] > 0]
        ups = [(z["m"] - z["tau"], z["s"]) for z in zs if z["sigma"] < 0]
        cap = H0 + max([abs(z["m"]) for z in zs] + [mp.mpf(0)])
        if lows:
            hv = max(l - L * abs(sv) for l, sv in lows)
        else:
            hv = min(u + L * abs(sv) for u, sv in ups) if ups else mp.mpf(0)
        hv = min(max(hv, -cap), cap)
        if cut is not None:
            hv *= min(1, min(mp.sqrt(sum((q - r) ** 2 for q, r in zip(x, xi))) for xi in S.X) / cut)
        return lin((hv, P1), (nu, yp)), hv

    def Q(x, t):
        Wv, hv = end_field(x)
        U = lin((1 - t, S.field(x)), (t, Wv))
        d = [xx + 1j * u - xi for xx, u, xi in zip(x, U, S.X[cone])]
        return d[0] ** 2 - d[1] ** 2 - d[2] ** 2 - d[3] ** 2, U, hv

    off = 2 * dot(S.frame_at("0.7")[0], lin((1, S.X[cusp]), (-1, S.X[cone])))
    best, at, count = -mp.inf, None, 0
    for lam in map(mp.mpf, lams):
        for mu in map(mp.mpf, mus):
            for phi in phis:
                pbar, e = S.frame_at(phi)
                for t in map(mp.mpf, ts):
                    roots = set()
                    for k in [None] + list(range(-40, -8, 2)):
                        z2 = (lam + off) * mu + (0 if k is None else mp.mpf(10) ** k)
                        ok = False
                        for _ in range(60):
                            if z2 <= 0 or z2 > mp.mpf("1e-6"):
                                break
                            x = lin((1, S.X[cusp]), (lam, P1), (mu, pbar), (mp.sqrt(z2), e))
                            try:
                                q, U, hv = Q(x, t)
                            except (AssertionError, ValueError):
                                break
                            new = (lam + off) * mu - dot(U, U)
                            if abs(new - z2) <= abs(z2) * mp.mpf(10) ** (-dps + 15):
                                z2, ok = new, True
                                break
                            z2 = new
                        if not ok or z2 <= 0 or z2 > mp.mpf("1e-6") or mp.nstr(z2, 8) in roots:
                            continue
                        roots.add(mp.nstr(z2, 8))
                        x = lin((1, S.X[cusp]), (lam, P1), (mu, pbar), (mp.sqrt(z2), e))
                        q, U, hv = Q(x, t)
                        n = lin((1, x), (-1, S.X[cone]))
                        scale = abs(2 * dot(U, n)) + abs(dot(n, n)) + mp.mpf(10) ** -300
                        count += 1
                        if q.imag / scale > best:
                            best, at = q.imag / scale, {"lam": float(lam), "mu": float(mu), "t": float(t), "h": float(hv)}
    return {"max_im_over_scale": float(best), "at": at, "points": count}


def h4_local_bounds(contour: fc.Contour, ds=(1e-2, 1e-3, 1e-4, 1e-5, 1e-6), n: int = 900, seed: int = 17,
                    h0: float = 1e-6, width: float = 0.05) -> dict:
    """The local lower bounds of Lemma H4 near the cusps, on the shells |X_i| <= |q_i|/2 of the three cones through
    each cusp x_j (frame of x_j, X_i = q_i - rho), with d = |x - x_j| and eps = h0/(delta1 w):
      own cone:            |Q_j| >= c (|X_j| + eps d |a_j| g_j),  g_j = min over the adjacent cones k across a
                           closing edge of |l_k|/|a_k|, l_{j-1} = beta D, l_{j+1} = -alpha D;
      adjacent cone:       |Q_k| >= c max(rho, |q_k|)               (across a closing edge);
      edge-(1,2) partner:  |Q_k| >= c (|X_k| + (h0/delta1) d max(rho, |q_k|))   (at x1, x2).
    Q_i = X_i + i h a_i is the invariant on the end chain. Returns the smallest ratio |Q_i| / bound per kind and
    cusp (the proof gives c = 1/(16 sqrt 2) for the own cone)."""
    rng = np.random.default_rng(seed)
    p1 = contour.p[0]
    nbar = _generic_null(contour)
    eps = h0 / (DELTA1 * width)

    def closes(a, b):
        return (min(a, b), max(a, b)) in {(1, 2), (2, 3), (0, 3)}

    out = {}
    for j in range(4):
        for d in ds:
            for _ in range(n):
                i = rng.choice([(j - 1) % 4, j, (j + 1) % 4])
                w = rng.normal(size=4)
                base = contour.x[j] + d * w / np.linalg.norm(w)
                nb = base - contour.x[i]
                c = 2 * fc.mdot(nbar, nb)
                if c == 0:
                    continue
                x = base - fc.mdot(nb, nb) / c * nbar
                if abs(np.linalg.norm(x - contour.x[j]) / d - 1) > 0.9:
                    continue
                pm, pp, D, al, be, yp, rho = contour.frame(j, x)
                q = {j: al * be * D, (j - 1) % 4: be * D * (1 + al), (j + 1) % 4: al * D * (be - 1)}[i]
                if q == 0:
                    continue
                x = x + rng.uniform(-1, 1) * abs(q) / 2 / (2 * fc.mdot(nbar, x - contour.x[i])) * nbar
                pm, pp, D, al, be, yp, rho = contour.frame(j, x)
                q = {j: al * be * D, (j - 1) % 4: be * D * (1 + al), (j + 1) % 4: al * D * (be - 1)}[i]
                X = contour.invariants(x)
                a = np.array([2 * fc.mdot(p1, x - xk) for xk in contour.x])
                Q = abs(X[i] + 1j * null_field(contour, x, h0, width)[0] * a[i])
                dd = np.linalg.norm(x - contour.x[j])
                if i == j:
                    gs = [abs(l) / abs(a[k]) for k, l in (((j - 1) % 4, be * D), ((j + 1) % 4, -al * D)) if closes(j, k)]
                    kind, lb = "own", abs(X[i]) + eps * dd * abs(a[j]) * min(gs)
                elif closes(i, j):
                    kind, lb = "adjacent", max(rho, abs(q))
                else:
                    kind, lb = "edge (1,2) partner", abs(X[i]) + (h0 / DELTA1) * dd * max(rho, abs(q))
                key = (j + 1, kind)
                out[key] = min(out.get(key, np.inf), Q / lb)
    return {k: float(v) for k, v in out.items()}


def timelike_margin_survey(n: int = 1500, seed: int = 3, nu0: float = 1e-6, h0: float = 1e-6, width: float = 0.05,
                           delta_c: float = 0.2, v_max: float = 1e-6, delta1: float = DELTA1) -> dict:
    """The three conditions of the timelike reduction lemma, at points of the four cones of the '+-' square in five
    families (near the pinch sphere, near the chords of the closing edges (3,4), (4,1), near the special base
    points, near the cusps, generic):
      b_i = -sigma V.(x - x_i) > 0 (the contour's own margin; counted where it fails off the edges);
      tau_eff_i = c tau_i + (1 - c) m_i > 0 (the end chain's strictness at its zero, with the cusp cutoff c);
      (M_T): L_h Kbar < 2 b_i + |a_i| tau_eff_i, with Kbar = sigma^2 |V^2| + 2 sigma |V.W| + 2 nu^2 rho and L_h the
      Lipschitz constant of h along p1 (envelope slope times c, plus its cap |p1|/delta1).
    Returns per family the number of points, the failures of b_i > 0, the largest (M_T) ratio and the smallest
    tau_eff/tau."""
    from .lorentzian_edges import _transverse_basis

    C = fc.Contour(region="+-")
    P1, P2, X2 = C.p[0], C.p[1], C.x[1]
    D = 2 * fc.mdot(P1, P2)
    E1, E2 = _transverse_basis(P1, P2)
    basis = np.vstack([E1, E2]).T

    def frame2(x):
        y = x - X2
        al, be = 2 * fc.mdot(y, P2) / D, 2 * fc.mdot(y, P1) / D
        yp = y - al * P1 - be * P2
        return yp, -fc.mdot(yp, yp), np.array([be, *np.linalg.lstsq(basis, yp, rcond=None)[0]])

    B3, B4, B1 = frame2(C.x[2])[2], frame2(C.x[3])[2], frame2(C.x[0])[2]

    def seg(pt, a, b):
        t = np.clip(np.dot(pt - a, b - a) / np.dot(b - a, b - a), 0, 1)
        return np.linalg.norm(pt - (a + t * (b - a)))

    def end_data(x):
        yp, rho, b = frame2(x)
        nu = nu0 * min(1.0, (min(seg(b, B3, B4), seg(b, B4, B1)) / delta_c) ** 2)
        zs = []
        for i in range(4):
            nn = x - C.x[i]
            a = 2 * fc.mdot(P1, nn)
            if a != 0:
                zs.append(dict(i=i, a=a, s=-(fc.mdot(nn, nn) + nu * nu * rho) / a, sigma=-np.sign(a),
                               m=-2 * nu * fc.mdot(yp, nn) / abs(a)))
        for z in zs:
            opp = [abs(z["s"] - u["s"]) for u in zs if u["sigma"] != z["sigma"]]
            z["tau"] = h0 * np.tanh((min(opp) if opp else np.inf) / width) + max(z["m"], 0.0) / 2
        L = 2 * h0 / width
        for z in zs:
            for u in zs:
                if z["sigma"] > 0 > u["sigma"]:
                    L = max(L, 2 * ((-z["m"] + z["tau"]) - (u["m"] - u["tau"])) / max(abs(z["s"] - u["s"]), 1e-300))
        lows = [(-z["m"] + z["tau"], z["s"]) for z in zs if z["sigma"] > 0]
        ups = [(z["m"] - z["tau"], z["s"]) for z in zs if z["sigma"] < 0]
        cap = h0 + max([abs(z["m"]) for z in zs] + [0.0])
        hv = max(l - L * abs(sv) for l, sv in lows) if lows else (min(u + L * abs(sv) for u, sv in ups) if ups else 0.0)
        c = min(1.0, min(np.linalg.norm(x - xi) for xi in C.x) / delta1)
        for z in zs:
            z["tau_eff"] = c * z["tau"] + (1 - c) * z["m"]
        return nu, yp, rho, zs, L * c + cap * np.linalg.norm(P1) / delta1, c * float(np.clip(hv, -cap, cap))

    rng = np.random.default_rng(seed)
    q = np.array([P1[0], -P1[1], -P1[2], -P1[3]])
    q = q / (2 * fc.mdot(P1, q))
    e1 = _transverse_basis(P1, q)[0]
    nbar = q + 0.37 * e1 / np.sqrt(-fc.mdot(e1, e1)) + 0.37 ** 2 * P1
    fams = {k: [] for k in ("sphere", "chords", "special", "cusps", "generic")}
    for _ in range(n):
        b = rng.uniform(0.02, 0.98)
        r = np.sqrt(D * b * (1 - b)) * (1 + 0.05 * rng.uniform(-1, 1))
        th = rng.uniform(0, 2 * np.pi)
        fams["sphere"].append(X2 + rng.normal() * P1 + b * P2 + r * (np.cos(th) * E1 + np.sin(th) * E2))
        a, bb = (B3, B4) if rng.random() < 0.5 else (B4, B1)
        pt = a + rng.uniform(0.02, 0.98) * (bb - a) + 10 ** rng.uniform(-5, -1) * rng.normal(size=3)
        fams["chords"].append(X2 + rng.normal() * P1 + pt[0] * P2 + pt[1] * E1 + pt[2] * E2)
        pt = [B3, B4, B1][rng.integers(3)] + 10 ** rng.uniform(-4, -1) * rng.normal(size=3)
        fams["special"].append(X2 + rng.normal() * P1 + pt[0] * P2 + pt[1] * E1 + pt[2] * E2)
        fams["cusps"].append(C.x[rng.integers(4)] + 10 ** rng.uniform(-6, -1) * rng.normal(size=4))
        fams["generic"].append(C.centre + rng.normal(size=4) * rng.choice([0.3, 1, 3]))
    out = {}
    for name, pts in fams.items():
        worst, cnt, bad, tmin, smin = 0.0, 0, 0, np.inf, np.inf
        for x0 in pts:
            for i in range(4):
                nb = x0 - C.x[i]
                cc = 2 * fc.mdot(nbar, nb)
                if cc == 0:
                    continue
                x = x0 - fc.mdot(nb, nb) / cc * nbar
                if np.linalg.norm(x - C.centre) > 7.5:
                    continue
                nu, yp, rho, zs, Lh, h = end_data(x)
                z = [u for u in zs if u["i"] == i]
                if not z:
                    continue
                V = C.field(x)
                nv = np.linalg.norm(V)
                sig = 1.0 if nv <= v_max else v_max / nv
                bi = -sig * fc.mdot(V, x - C.x[i])
                if bi <= 0:
                    bad += C.distance_to_edges(x) > 1e-9
                    continue
                Wv = nu * yp + h * P1
                Kbar = sig ** 2 * abs(fc.mdot(V, V)) + 2 * sig * abs(fc.mdot(V, Wv)) + 2 * nu * nu * rho
                cnt += 1
                worst = max(worst, Lh * Kbar / (2 * bi + abs(z[0]["a"]) * max(z[0]["tau_eff"], 0.0)))
                tmin = min(tmin, z[0]["tau_eff"] / (z[0]["tau"] + 1e-300))
                smin = min(smin, z[0]["tau_eff"] / (abs(z[0]["m"]) + h0 * np.tanh(1e-3 / width)))
        out[name] = {"points": cnt, "b_not_positive": int(bad), "max_MT_ratio": float(worst), "min_tau_eff_ratio": float(tmin),
                     "min_strictness": float(smin)}
    return out


def homotopy_uniform_bound(contour: fc.Contour, n: int = 1500, seed: int = 9, ts=np.linspace(0, 1, 41),
                           v_max: float = 1e-6, h0: float = 1e-6, width: float = 0.05, delta1=DELTA1) -> dict:
    """Lemma H5: along the spacelike homotopy U_t = (1 - t) sigma V + t W, the smallest value over t of
    |x0i^2(x + i U_t)| / min(|x0i^2 at t = 0|, |x0i^2 at t = 1|), at points of the cones (moved along a generic null
    direction, then off the cone by 1e-14 to 1e-8), near the edges, the cusps, the null lines and generic. The
    proof gives c5 = h0/(2w). Most of these points have |X| >= 2 K_i, where the bound is trivial, so the sample
    checks the lemma but does not test its constant."""
    rng = np.random.default_rng(seed)
    p1 = contour.p[0]
    nbar = _generic_null(contour)
    lines = [contour.x[0], contour.x[0], contour.x[2], contour.x[3]]

    def Q(x, i, t):
        U = (1 - t) * _shrink(contour, x, v_max) + t * null_field(contour, x, h0, width, delta1)[0] * p1
        z = x + 1j * U - contour.x[i]
        return fc.mdot(z, z)

    out = {}
    for name in ("edges", "cusps", "lines", "generic"):
        worst, count = np.inf, 0
        for _ in range(n):
            i = rng.integers(4)
            if name == "edges":
                j = rng.choice([(i - 1) % 4, i])
                base = contour.x[j] + rng.uniform(0.02, 0.98) * contour.p[j] + 10 ** rng.uniform(-7, -2) * rng.normal(size=4)
            elif name == "cusps":
                base = contour.x[rng.choice([(i - 1) % 4, i, (i + 1) % 4])] + 10 ** rng.uniform(-6, -2) * rng.normal(size=4)
            elif name == "lines":
                base = (lines[i] + rng.choice([-1, 1]) * 10 ** rng.uniform(-3, 1) * p1
                        + 10 ** rng.uniform(-7, -2) * rng.normal(size=4))
            else:
                base = contour.centre + rng.normal(size=4) * rng.choice([0.3, 1, 3])
            nb = base - contour.x[i]
            c = 2 * fc.mdot(nbar, nb)
            if c == 0:
                continue
            x = base - fc.mdot(nb, nb) / c * nbar
            if np.linalg.norm(x - contour.centre) > 7.5:
                continue
            x = x + 10 ** rng.uniform(-14, -8) * rng.normal(size=4)
            q = np.array([abs(Q(x, i, t)) for t in ts])
            ref = min(q[0], q[-1])
            if ref > 0:
                count += 1
                worst = min(worst, q.min() / ref)
        out[name] = {"points": count, "min_ratio": float(worst)}
    return out


def shrink_uniform_bound(contour: fc.Contour, radii=(0.5, 2, 5, 1e2, 1e4, 1e6), n: int = 200, seed: int = 5,
                         v_max: float = 1e-6, n_lam: int = 400) -> dict:
    """Lemma H5': along the shrink x + i lam V, sigma <= lam <= 1, the smallest value of
    |x0i^2(x + i lam V)| / |x0i^2(x + i sigma V)|, at points of the cones (moved along a generic null direction) at
    the given distances from the centre, including the cancellation set X = lam*^2 V^2 and its neighbourhood.
    Also the largest |V^2| / b on {|X| < 2|V^2|}, which the proof needs to be at most 1. The lemma gives 1/4.
    In float64 the cancellation set is reached at radii >= 1e2 only for lam* close to 1; points with b < 0 are
    skipped and the blend zone is not sampled (a 40-digit check with exact placement is described in the text)."""
    rng = np.random.default_rng(seed)
    nbar = _generic_null(contour)

    def on_cone(base, i, X=0.0):
        nb = base - contour.x[i]
        c = 2 * fc.mdot(nbar, nb)
        return None if c == 0 else base + (X - fc.mdot(nb, nb)) / c * nbar

    out = {}
    for R in radii:
        worst, cnt, theta = np.inf, 0, 0.0
        for _ in range(n):
            i = rng.integers(4)
            u = rng.normal(size=4)
            xc = on_cone(contour.centre + R * u / np.linalg.norm(u), i)
            if xc is None or np.linalg.norm(contour.field(xc)) <= v_max:
                continue
            V0 = contour.field(xc)
            for frac in (0.0, 0.3, 0.6, 0.9, 1.0):
                lam_star = (v_max / np.linalg.norm(V0)) ** frac
                x = on_cone(xc, i, lam_star ** 2 * fc.mdot(V0, V0) * rng.choice([1.0, 1 + 1e-3, 1 - 1e-3, 2.0]))
                if x is None:
                    continue
                V = contour.field(x)
                nv = np.linalg.norm(V)
                if nv <= v_max:
                    continue
                sig = v_max / nv
                nn = x - contour.x[i]
                X, v2, b = fc.mdot(nn, nn), fc.mdot(V, V), -fc.mdot(V, nn)
                if b < 0:
                    continue
                lams = np.geomspace(sig, 1, n_lam)
                q = np.abs(X - lams ** 2 * v2 - 2j * lams * b)
                cnt += 1
                worst = min(worst, q.min() / abs(X - sig ** 2 * v2 - 2j * sig * b))
                if abs(X) < 2 * abs(v2):
                    theta = max(theta, abs(v2) / b)
        out[R] = {"points": cnt, "min_ratio": float(worst), "max_V2_over_b_on_cancellation": float(theta)}
    return out


def small_B_points_in_strips(contour: fc.Contour, n: int = 20000, seed: int = 0, B_star: float = 1.2e-24) -> dict:
    """The contrapositive of the lower bound in Lemma H2: points exactly on a cone, built from frame coordinates near
    the triangle T with small rho (rho = q_i(alpha, beta), so that x0i^2 = 0), inside the ball. Counts those with
    B < 1e-22 and B < B_star, and how many of the latter lie outside every strip (the proof says none)."""
    from .lorentzian_edges import _transverse_basis

    in_strip = _strip_test(contour)
    rng = np.random.default_rng(seed)
    small = tiny = outside = 0
    for _ in range(n):
        j = rng.integers(4)
        pm, pp = contour.p[(j - 1) % 4], contour.p[j]
        D = 2 * fc.mdot(pm, pp)
        e1, e2 = (e / np.sqrt(-fc.mdot(e, e)) for e in _transverse_basis(pm, pp))
        k = rng.integers(5)                         # near an edge, near a vertex, or near the third side
        eps = 10 ** rng.uniform(-9, -3)
        if k == 0:
            al, be = eps * rng.normal(), rng.uniform(-0.01, 1.01)
        elif k == 1:
            al, be = -rng.uniform(-0.01, 1.01), eps * rng.normal()
        elif k == 2:
            al, be = eps * rng.normal(), 1 + eps * rng.normal()
        elif k == 3:
            al, be = -1 + eps * rng.normal(), eps * rng.normal()
        else:
            be = rng.uniform(0, 1)
            al, be = be - 1 + eps * rng.normal(), be
        i = rng.choice([(j - 1) % 4, j, (j + 1) % 4])
        q = {j: al * be * D, (j + 1) % 4: al * D * (be - 1), (j - 1) % 4: be * D * (1 + al)}[i]
        if q < 0:
            continue
        ph = rng.uniform(0, 2 * np.pi)
        x = contour.x[j] + al * pm + be * pp + np.sqrt(q) * (np.cos(ph) * e1 + np.sin(ph) * e2)
        if np.linalg.norm(x - contour.centre) > contour.radius:
            continue
        m = contour.weights(x)
        B = sum(m[kk] * -contour.frame_bound(kk, x) for kk in range(4))
        tiny += B < 1e-22
        if B < B_star:
            small += 1
            outside += not in_strip(x)
    return {"B_below_1e-22": int(tiny), "B_below_B_star": int(small), "outside_strips": int(outside)}


def lower_bound_outside_strips(contour: fc.Contour, n: int = 20000, seed: int = 0) -> dict:
    """Lemma H2 away from the edges and cusps: B = sum_j m_j (kappa |D_j| Psi_j/2 + nu rho_j) on points of the
    cones inside the ball, outside the strips S_j^+- of GATE_6_CONTOUR and the balls of radius DELTA1 around the
    cusps, sampled near the strip boundaries where B is smallest. The proof gives B >= 1.2e-24."""
    in_strip = _strip_test(contour)
    rng = np.random.default_rng(seed)
    pbar = _generic_null(contour)
    a1 = fc.certificate(contour)["a1"]

    vals = []
    for _ in range(n):
        i, j = rng.integers(4), rng.integers(4)
        base = (contour.x[j] + rng.uniform(-0.2, 1.2) * contour.p[j]
                + rng.choice([1, 3, 10, 100]) * a1 * 10 ** rng.uniform(-1, 0) * rng.normal(size=4))
        nb = base - contour.x[i]
        c = 2 * fc.mdot(pbar, nb)
        if c == 0:
            continue
        x = base - fc.mdot(nb, nb) / c * pbar
        if (np.linalg.norm(x - contour.centre) > contour.radius
                or min(np.linalg.norm(x - xc) for xc in contour.x) < DELTA1 or in_strip(x)):
            continue
        m = contour.weights(x)
        vals.append(sum(m[k] * -contour.frame_bound(k, x) for k in range(4)))
    return {"points": len(vals), "min_B": float(min(vals))}


def timelike_homotopy_survey(kind: str, n: int = 250, seed: int = 31, variant: str = "plain", nu0: float = 1e-6,
                             h0: float = 1e-6, width: float = 0.05, delta_c: float = 0.2, v_max: float = 1e-6,
                             cusp_cutoff=None) -> dict:
    """The timelike homotopy in four dimensions (Contour region '+-'): U_t = (1 - t) sigma V + t W with the end field
    W = nu(b) y + h p1 of GATE_6_GLOBAL (y the transverse part in the frame of x2, nu(b) switched off at the chords
    of the closing edges (3,4) and (4,1)), h a sum of bumps of sign sigma_i at the zeros of the end invariants on
    the p1-line, amplitude 2|m_i| where the rotation leaves m_i < 0 plus h0 tanh(gap/w) (variant 'plain': only where
    m_i <= 0; variant 'phased': for every zero, times 1 - nu/nu0; variant 'envelope': the McShane envelope
    max_i (l_i - L |s - s_i|) of the one-sided bounds at the zeros, admissible on every slice where the slope L
    is finite, times min(1, dist(x, cusps)/cusp_cutoff) if cusp_cutoff is given). On points of the cones of the
    kind 'sphere',
    'chords', 'special' or 'generic', the zero of Re Q_i(t) is followed along p1 for 11 values of t; counts the
    zeros where Im >= 0."""
    from .lorentzian_edges import _transverse_basis

    C = fc.Contour(region="+-")
    P1, P2, X2 = C.p[0], C.p[1], C.x[1]
    D = 2 * fc.mdot(P1, P2)
    E1, E2 = _transverse_basis(P1, P2)
    basis = np.vstack([E1, E2]).T

    def frame2(x):
        y = x - X2
        al, be = 2 * fc.mdot(y, P2) / D, 2 * fc.mdot(y, P1) / D
        yp = y - al * P1 - be * P2
        return al, be, yp, -fc.mdot(yp, yp)

    def base(x):
        al, be, yp, rho = frame2(x)
        return np.array([be, *np.linalg.lstsq(basis, yp, rcond=None)[0]])

    B3, B4, B1 = base(C.x[2]), base(C.x[3]), base(C.x[0])

    def seg(pt, a, b):
        t = np.clip(np.dot(pt - a, b - a) / np.dot(b - a, b - a), 0, 1)
        return np.linalg.norm(pt - (a + t * (b - a)))

    def nu_of(x):
        pt = base(x)
        return nu0 * min(1.0, (min(seg(pt, B3, B4), seg(pt, B4, B1)) / delta_c) ** 2)

    def h_of(x, nu):
        al, be, yp, rho = frame2(x)
        X = C.invariants(x)
        a = np.array([2 * fc.mdot(P1, x - xi) for xi in C.x])
        imC = np.array([2 * nu * fc.mdot(yp, x - xi) for xi in C.x])
        zs = [dict(s=-(X[i] + nu * nu * rho) / a[i], sigma=-np.sign(a[i]), m=-imC[i] / abs(a[i]))
              for i in range(4) if a[i] != 0]
        if variant == "envelope":
            # the McShane envelope: lower bounds l_i = -m_i + tau_i where h must be positive (sigma_i = +1), upper
            # bounds u_k = m_k - tau_k where it must be negative; tau = h0 tanh(gap/w); slope L from the pairs
            for z in zs:
                opp = [abs(z["s"] - u["s"]) for u in zs if u["sigma"] != z["sigma"]]
                z["tau"] = h0 * np.tanh((min(opp) if opp else np.inf) / width) + max(z["m"], 0.0) / 2
            L = 2 * h0 / width
            for z in zs:
                for u in zs:
                    if z["sigma"] > 0 > u["sigma"]:
                        need = (-z["m"] + z["tau"]) - (u["m"] - u["tau"])
                        L = max(L, 2 * need / max(abs(z["s"] - u["s"]), 1e-300))
            lows = [(-z["m"] + z["tau"], z["s"]) for z in zs if z["sigma"] > 0]
            ups = [(z["m"] - z["tau"], z["s"]) for z in zs if z["sigma"] < 0]
            cap = h0 + max([abs(z["m"]) for z in zs] + [0.0])
            if lows:
                hv = max(l - L * abs(sv) for l, sv in lows)
            else:
                hv = min(u + L * abs(sv) for u, sv in ups) if ups else 0.0
            hv = float(np.clip(hv, -cap, cap))
            if cusp_cutoff is not None:
                hv *= min(1.0, min(np.linalg.norm(x - xi) for xi in C.x) / cusp_cutoff)
            return hv
        tot = 0.0
        for z in zs:
            opp = [abs(z["s"] - u["s"]) for u in zs if u["sigma"] != z["sigma"]]
            gap = min(opp) if opp else np.inf
            wid = gap / 3 if opp else 1.0
            if variant == "plain":
                amp = 2 * max(-z["m"], 0.0) + h0 * np.tanh(gap / width) * (1.0 if z["m"] <= 0 else 0.0)
            else:
                amp = 2 * max(-z["m"], 0.0) + (1 - nu / nu0) * h0 * np.tanh(gap / width)
            tot += z["sigma"] * amp * np.exp(-(z["s"] / max(wid, 1e-300)) ** 2)
        return tot

    def U(x, t):
        v = C.field(x)
        nv = np.linalg.norm(v)
        v = v if nv <= v_max else v * (v_max / nv)
        nu = nu_of(x)
        return (1 - t) * v + t * (h_of(x, nu) * P1 + nu * frame2(x)[2])

    def Q(x, t, i):
        z = x + 1j * U(x, t) - C.x[i]
        return fc.mdot(z, z)

    rng = np.random.default_rng(seed)

    def sample():
        if kind == "sphere":
            b = rng.uniform(0.02, 0.98)
            r = np.sqrt(D * b * (1 - b)) * (1 + 0.05 * rng.uniform(-1, 1))
            th = rng.uniform(0, 2 * np.pi)
            return X2 + rng.normal() * P1 + b * P2 + r * (np.cos(th) * E1 + np.sin(th) * E2)
        if kind in ("chords", "special"):
            if kind == "chords":
                a, b = (B3, B4) if rng.random() < 0.5 else (B4, B1)
                pt = a + rng.uniform(0.02, 0.98) * (b - a) + 10 ** rng.uniform(-5, -1) * rng.normal(size=3)
            else:
                pt = [B3, B4, B1][rng.integers(3)] + 10 ** rng.uniform(-4, -1) * rng.normal(size=3)
            return X2 + rng.normal() * P1 + pt[0] * P2 + pt[1] * E1 + pt[2] * E2
        return C.centre + rng.normal(size=4) * rng.choice([0.3, 1.0, 3.0])

    ts = np.linspace(0.0, 1.0, 11)
    ok = bad = nc = 0
    worst = np.inf
    for _ in range(n):
        x0 = sample()
        for i in range(4):
            a = 2 * fc.mdot(P1, x0 - C.x[i])
            if a == 0:
                continue
            x = x0 - C.invariants(x0)[i] / a * P1
            if np.linalg.norm(x - C.centre) > 7.5:
                continue
            m, conv = np.inf, True
            for t in ts:
                s = 0.0
                for _ in range(40):
                    step = Q(x + s * P1, t, i).real / a
                    s -= step
                    if abs(step) <= 1e-15 * (1 + abs(s)):
                        break
                else:
                    conv = False
                xs = x + s * P1
                scale = np.linalg.norm(U(xs, t)) * np.linalg.norm(xs - C.x[i]) + 1e-300
                m = min(m, -Q(xs, t, i).imag / scale)
            if not conv:
                nc += 1
                continue
            ok += 1
            worst = min(worst, m)
            bad += m <= 0
    return {"converged": ok, "not_converged": nc, "wrong_sign": bad, "min_margin": float(worst)}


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


# --------------------------------------------------------------------------
# Lemma H5'' next to L12, and the keyhole chain against the end chain (Lemma S')
# --------------------------------------------------------------------------
def _light_cone_frame(p1):
    """A null n with 2 p1.n = 1 and an orthonormal spacelike basis (e1, e2) of span(p1, n)^perp."""
    n = np.array([p1[0], -p1[1], -p1[2], -p1[3]])
    n = n / (2 * fc.mdot(p1, n))
    basis = []
    for v in np.eye(4):
        w_ = v - 2 * fc.mdot(v, n) * p1 - 2 * fc.mdot(v, p1) * n
        for b in basis:
            w_ = w_ + fc.mdot(w_, b) * b
        if np.sqrt(abs(fc.mdot(w_, w_))) > 1e-8:
            basis.append(w_ / np.sqrt(-fc.mdot(w_, w_)))
        if len(basis) == 2:
            break
    return n, basis[0], basis[1]


def time_margin_ratio(contour: fc.Contour, cusp: int = 1, deltas=(1e-2, 1e-3), h0: float = 1e-6,
                      width: float = 0.05, v_max: float = 1e-6, delta1=DELTA1) -> float:
    """Lemma H5'' next to L12 beyond the cusp: the smallest ratio of |x0J^2(x + i U_t)| to
    max(|X_J|, (1-t) b_J), J the cusp's own cone and its (1,2) partner, at x = x_j + delta p1 + tau n + y
    for tau = +-delta^2 10^-k (k = 0..3), |y|^2/|tau| in {0.01, 0.1, 0.5}, two directions of y and t on
    [0, 1 - delta]. The lemma gives at least h0/w."""
    p1 = contour.p[0]
    n, e1, e2 = _light_cone_frame(p1)
    xj = contour.x[cusp]
    partner = contour.x[1 - cusp] if cusp in (0, 1) else None
    worst = np.inf
    for delta in deltas:
        ts = np.linspace(0, 1 - delta, 21)
        for sign in (1, -1):
            for k in range(4):
                tau = sign * delta ** 2 * 10.0 ** (-k)
                for ratio in (0.01, 0.1, 0.5):
                    for e in (e1, (e1 + e2) / np.sqrt(2)):
                        x = xj + delta * p1 + tau * n + np.sqrt(ratio * abs(tau)) * e
                        sV = _shrink(contour, x, v_max)
                        h = null_field(contour, x, h0, width, delta1)[0]
                        for xJ in [xj] + ([partner] if partner is not None else []):
                            XJ = fc.mdot(x - xJ, x - xJ)
                            bJ = -fc.mdot(sV, x - xJ)
                            for t in ts:
                                z = x + 1j * ((1 - t) * sV + t * h * p1) - xJ
                                worst = min(worst, abs(fc.mdot(z, z)) / max(abs(XJ), (1 - t) * bJ))
    return float(worst)


def keyhole_slice_ratio(contour: fc.Contour, x, h0: float = 1e-6, width: float = 0.05, delta1=DELTA1) -> float:
    """Lemma S': on the line x + alpha p1, the integral of |Omega| (F = 1) over the keyhole of the slice
    (circle of radius 0.4 D around the zero apart, D the distance to the nearest other zero, and the two lips
    of the vertical ray) divided by the integral over the slice of the end chain alpha + i h(alpha), with
    the Jacobian |1 + i dh/dalpha|. 0 if all zeros lie on one side (no keyhole); nan if the groups cannot
    be separated in double precision."""
    from scipy.integrate import quad

    p1 = contour.p[0]
    X = np.array([fc.mdot(x - xi, x - xi) for xi in contour.x])
    a = np.array([2 * fc.mdot(p1, x - xi) for xi in contour.x])
    if np.any(a == 0):
        return float("nan")
    zr = -X / a
    hfun = lambda al: null_field(contour, x + al * p1, h0, width, delta1)[0]
    up, lo = [k for k in range(4) if a[k] > 0], [k for k in range(4) if a[k] < 0]
    if not up or not lo:
        return 0.0
    grp = up if len(up) < len(lo) else lo
    if len(grp) != 1:
        return float("nan")
    i = grp[0]
    hi = hfun(zr[i])
    if not np.isfinite(hi):
        return float("nan")
    st = -np.sign(hi) * 1j if hi != 0 else 1j
    D = min(abs(zr[k] - zr[i]) for k in range(4) if k != i)
    r = 0.4 * D
    g = lambda al: 1.0 / abs(np.prod(a * (al - zr)))
    kh = quad(lambda th: g(zr[i] + r * np.exp(1j * th)) * r, 0, 2 * np.pi, limit=200, epsabs=0, epsrel=1e-8)[0]
    kh += 2 * quad(lambda tt: g(zr[i] + st * r * np.exp(tt)) * r * np.exp(tt), 0, 80, limit=400,
                   epsabs=0, epsrel=1e-8)[0]

    def gam(al):
        e = max(1e-9, 1e-6 * abs(al))
        dh = (hfun(al + e) - hfun(al - e)) / (2 * e)
        return abs(1 + 1j * dh) / abs(np.prod(a * (al + 1j * hfun(al) - zr)))

    pts = sorted(set(zr))
    edges = [-np.inf] + pts + [np.inf]
    gm = 0.0
    for l0, l1 in zip(edges[:-1], edges[1:]):
        if np.isfinite(l0) and np.isfinite(l1):
            seg = [l0] + [l0 + (l1 - l0) * q for q in (1e-9, 1e-6, 1e-3, 0.5, 1 - 1e-3, 1 - 1e-6, 1 - 1e-9)] + [l1]
            for u0, u1 in zip(seg[:-1], seg[1:]):
                gm += quad(gam, u0, u1, limit=400, epsabs=0, epsrel=1e-7)[0]
        else:
            gm += quad(gam, l0, l1, limit=400, epsabs=0, epsrel=1e-7)[0]
    return float(kh / gm)
