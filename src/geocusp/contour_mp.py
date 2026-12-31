"""The contour of docs/GATE_6_CONTOUR.md in arbitrary precision, in R^(1, 3+k).

`feynman_contour.Contour` evaluates the field in float64. That is enough for
surveys at generic points, but it fails in three places: within about 1e-9 of
an edge the sign of Im x0i^2 is lost; within about 1e-15 of a null line
through two adjacent cusps the real parts of the invariants are lost, and with
them the phase of z; and near the degenerate squares the small diagonal is
below the rounding of the edges, so the float64 field is not a realisation of
the contour at all. This module evaluates the same field with mpmath, with
edges that are null to the working precision, so that those regions can be
examined. It follows `Contour.field` and `feynman_contour.field_extended`
line by line; `tests/test_contour_mp.py` compares the two at generic points.

Vectors are lists of mpmath numbers, (t, x, y, z); the extra coordinates e of
dimensional regularisation are a list of any length (empty for four
dimensions). The working precision is mpmath's: set `mp.mp.dps` before
constructing the contour, because the edges are computed then and are null
only to the precision in force at that moment.
"""
from __future__ import annotations

import mpmath as mp


def mdot(a, b):
    """Minkowski product, signature (+, -, -, -); bilinear, no conjugation."""
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


def _add(a, b):
    return [x + y for x, y in zip(a, b)]


def _sub(a, b):
    return [x - y for x, y in zip(a, b)]


def _scale(c, a):
    return [c * x for x in a]


def smoothstep(u):
    u = min(max(u, mp.mpf(0)), mp.mpf(1))
    return u * u * (3 - 2 * u)


def _phi(t):
    """C^2 convex: t^3/3 on [0, 1], t^2 - t + 1/3 beyond, 0 for t <= 0."""
    t = max(t, mp.mpf(0))
    return t**3 / 3 if t <= 1 else t * t - t + mp.mpf(1) / 3


def _dphi(t):
    t = max(t, mp.mpf(0))
    return t * t if t <= 1 else 2 * t - 1


def _faces(beta, alpha):
    # T = {l_k <= 0}: l_1 = -beta, l_2 = alpha, l_3 = beta - alpha - 1, normals in (beta, alpha)
    return ((-beta, (-1, 0)), (alpha, (0, 1)), (beta - alpha - 1, (1, -1)))


def triangle_potential(beta, alpha):
    return sum(_phi(l) for l, _ in _faces(beta, alpha))


def triangle_gradient(beta, alpha):
    """(d_beta, d_alpha) = grad Psi at P = (beta, alpha)."""
    d_beta = sum(_dphi(l) * n[0] for l, n in _faces(beta, alpha))
    d_alpha = sum(_dphi(l) * n[1] for l, n in _faces(beta, alpha))
    return d_beta, d_alpha


def square(region: str, angle):
    """Null edges p1..p4 with s = (p1+p2)^2, t = (p2+p3)^2, as in
    `lorentzian_edges.light_like_square`, to the working precision."""
    angle = mp.mpf(angle)
    c, sn = mp.cos(angle), mp.sin(angle)
    one, zero = mp.mpf(1), mp.mpf(0)
    if region == "--":
        p = [[one, zero, zero, one], [-one, -sn, zero, -c], [one, zero, zero, -one], [-one, sn, zero, c]]
    elif region == "+-":
        p = [[one, zero, zero, one], [one, zero, zero, -one], [-one, -sn, zero, -c], [-one, sn, zero, c]]
    elif region == "-+":
        p = [[-one, sn, zero, c], [one, zero, zero, one], [one, zero, zero, -one], [-one, -sn, zero, -c]]
    else:
        raise ValueError("region must be '--', '+-' or '-+'")
    s12, s23 = _add(p[0], p[1]), _add(p[1], p[2])
    return p, mdot(s12, s12), mdot(s23, s23)


class ContourMP:
    """The displacement x0 -> x0 + i V(x0), and e -> e + i V_e, in mpmath."""

    def __init__(self, region="--", angle=1.1, kappa=2e-8, nu=1.5e-7, kappa_far=2e-3,
                 delta0=0.025, radius=8.0, tau0=8.0, scale=1):
        """`scale` multiplies the edges of the square; delta0, radius and tau0 are taken as
        given, in the units of the rescaled square (as in `feynman_contour.tuned_contour`)."""
        self.region = region
        self.angle = mp.mpf(angle)
        self.scale = mp.mpf(scale)
        if not self.scale > 0:
            raise ValueError("scale must be positive")
        self.kappa, self.nu, self.kappa_far = mp.mpf(kappa), mp.mpf(nu), mp.mpf(kappa_far)
        self.delta0, self.radius, self.tau0 = mp.mpf(delta0), mp.mpf(radius), mp.mpf(tau0)
        p, s, t = square(region, self.angle)
        self.p = [_scale(self.scale, edge) for edge in p]
        self.s, self.t = self.scale**2 * s, self.scale**2 * t
        self.x = [[mp.mpf(0)] * 4]
        for k in range(3):
            self.x.append(_add(self.x[-1], self.p[k]))
        self.centre = _scale(mp.mpf(1) / 4, [sum(pt[a] for pt in self.x) for a in range(4)])
        e_t = [mp.mpf(1), mp.mpf(0), mp.mpf(0), mp.mpf(0)]
        self.c_past = _sub(self.centre, _scale(self.tau0, e_t))
        self.c_future = _add(self.centre, _scale(self.tau0, e_t))
        self.D = [2 * mdot(self.p[(j - 1) % 4], self.p[j]) for j in range(4)]

    @classmethod
    def from_contour(cls, contour):
        """The same contour as a `feynman_contour.Contour` (its float constants are taken exactly).

        A contour rescaled by `tuned_contour(scale=...)` is reproduced with that scale. Any
        other change to the edges of the float contour is refused."""
        scale = abs(float(contour.p[0][0]))
        out = cls(contour.region, contour.angle, contour.kappa, contour.nu, contour.kappa_far,
                  contour.delta0, contour.radius, contour.tau0, scale)
        worst = max(abs(a - float(b)) for pm, pf in zip(out.p, contour.p) for a, b in zip(pm, pf))
        offset = max(abs(a - float(b)) for a, b in zip(out.c_past, contour.c_past))
        if worst > 1e-12 * scale or offset > 1e-12 * max(scale, float(out.tau0)):
            raise ValueError("from_contour: the float contour is not light_like_square up to a scale")
        return out

    @classmethod
    def scaled_family(cls, region: str, d, end: str = "pi"):
        """The family of GATE_6_PHASE section 7.1 at distance d from a degenerate end:
        delta0 = (3/64)|D'|, kappa = nu = 2^-20 delta0 |D'|, kappa' = 2^-9 |D'|^(1/2),
        R = tau0 = 9, with |D'| = 4 sin^2(d/2) the small diagonal. The certificates of
        `scaled_limit` cover d <= 0.1."""
        d = mp.mpf(d)
        if not 0 < d < mp.pi / 2:
            raise ValueError("need 0 < d < pi/2 (the family is certified for d <= 0.1)")
        if end == "pi":
            angle = mp.pi - d
        elif end == "0" and region == "--":
            angle = d
        else:
            raise ValueError("end is 'pi', or '0' in the region '--'")
        small = 4 * mp.sin(d / 2) ** 2
        delta0 = mp.mpf(3) / 64 * small
        kappa = delta0 * small / 2**20
        return cls(region, angle, kappa, kappa, mp.sqrt(small) / 2**9, delta0, 9, 9)

    # ---- invariants -------------------------------------------------------
    def invariants(self, x0, e=()):
        """x0i^2 - e.e for real or complex (x0, e)."""
        mu = sum(c * c for c in e)
        return [mdot(_sub(x0, xi), _sub(x0, xi)) - mu for xi in self.x]

    # ---- frame data -------------------------------------------------------
    def frame(self, j, x0):
        """(alpha, beta, yperp, rho) in the frame of the cusp x_j (four-dimensional part)."""
        pm, pp, D = self.p[(j - 1) % 4], self.p[j], self.D[j]
        y = _sub(x0, self.x[j])
        alpha, beta = 2 * mdot(y, pp) / D, 2 * mdot(y, pm) / D
        yperp = _sub(_sub(y, _scale(alpha, pm)), _scale(beta, pp))
        return alpha, beta, yperp, -mdot(yperp, yperp)

    def frame_field(self, j, x0):
        pm, pp, D = self.p[(j - 1) % 4], self.p[j], self.D[j]
        alpha, beta, yperp, _ = self.frame(j, x0)
        d_beta, d_alpha = triangle_gradient(beta, alpha)
        sign = -1 if D > 0 else 1                    # reversed where the diagonal is timelike
        longitudinal = _add(_scale(d_beta, pm), _scale(d_alpha, pp))
        return _add(_scale(sign * self.kappa, longitudinal), _scale(self.nu, yperp))

    # ---- the field --------------------------------------------------------
    def weights(self, x0, e=()):
        X = self.invariants(x0, e)
        return [smoothstep(abs(X[(j + 2) % 4]) / self.delta0 - 1) for j in range(4)]

    def blend(self, x0, e=()):
        y = _sub(x0, self.centre)
        r = mp.sqrt(sum(c * c for c in y) + sum(c * c for c in e))
        return smoothstep(r / self.radius - 1)

    def cutoffs(self, x0, e=()):
        """(Theta_+, Theta_-): the weights of the far fields about c_past and c_future."""
        y = _sub(x0, self.centre)
        space = mp.sqrt(sum(c * c for c in y[1:]) + sum(c * c for c in e))
        if space > 0:
            theta = y[0] / space
        else:                                        # on the time axis; at the centre both vanish
            theta = mp.inf if y[0] > 0 else -mp.inf if y[0] < 0 else mp.mpf(0)
        quarter = mp.mpf(1) / 4
        return smoothstep((theta - quarter) / quarter), smoothstep((-theta - quarter) / quarter)

    def field(self, x0, e=()):
        """(V4, Ve) at the real point (x0, e)."""
        e = list(e)
        g = self.blend(x0, e)
        v4, radial = [mp.mpf(0)] * 4, mp.mpf(0)      # Ve = radial * e
        if g < 1:
            for j, m in enumerate(self.weights(x0, e)):
                if m > 0:
                    v4 = _add(v4, _scale((1 - g) * m, self.frame_field(j, x0)))
                    radial += (1 - g) * m * self.nu
        if g > 0:
            up, down = self.cutoffs(x0, e)
            far = _add(_scale(up, _sub(x0, self.c_past)), _scale(down, _sub(x0, self.c_future)))
            v4 = _add(v4, _scale(-g * self.kappa_far, far))
            radial += -g * self.kappa_far * (up + down)
        return v4, _scale(radial, e)

    def displaced(self, x0, e=(), lam=1):
        """The invariants at (x0 + i lam V4, e + i lam Ve), and the field."""
        v4, ve = self.field(x0, e)
        z = [a + 1j * lam * b for a, b in zip(x0, v4)]
        w = [a + 1j * lam * b for a, b in zip(e, ve)]
        return self.invariants(z, w), (v4, ve)

    # ---- phases -----------------------------------------------------------
    @staticmethod
    def branch_argument(value):
        """Argument on the branch continued from the Feynman prescription, in (-3pi/2, pi/2]."""
        a = mp.arg(value)
        return a - 2 * mp.pi if a > mp.pi / 2 else a

    def phases(self, X):
        """u_i = pi + arg X_i."""
        return [mp.pi + self.branch_argument(v) for v in X]

    def arg_z(self, X):
        a = [self.branch_argument(v) for v in X]
        return a[1] + a[3] - a[0] - a[2] + mp.pi * ((self.s > 0) - (self.t > 0))

    def timelike_cusps(self):
        return [j for j in range(4) if self.D[j] > 0]

    def k_values(self, X):
        """{c: K_c = u_c - u_{c-1} - u_{c+1}} at the cusps with a timelike diagonal (GATE_6_PHASE)."""
        u = self.phases(X)
        return {c: u[c] - u[(c - 1) % 4] - u[(c + 1) % 4] for c in self.timelike_cusps()}


def cusp_ball_data(contour: "ContourMP", j: int, i: int, alpha, beta, rho, angle, h0="1e-6", width="0.05",
                   delta1="0.02", v_max="1e-6") -> dict:
    """The quantities of GATE_6_GLOBAL Lemmas H2 and H2'' at x = x_j + alpha p_{j-1} + beta p_j + y, |y|^2 = rho.

    Only the frame of x_j is used, which is exact within about 0.0088 of a cusp of the default contour (Lemma H7).
    The offsets x - x_i are formed from the frame coordinates, so nothing cancels at small distance.
    Returns X = x0i^2, a = a_i, h, b = b_i, V2 = V~^2, Vp = V~.p1, K = K_i, d, the Euclidean distance from x_j,
    and the point x itself."""
    h0, width, delta1, v_max = (mp.mpf(v) for v in (h0, width, delta1, v_max))
    pm, pp, D, p1 = contour.p[(j - 1) % 4], contour.p[j], contour.D[j], contour.p[0]
    basis = []
    for k in range(4):                              # Minkowski-orthonormal basis of the transverse plane
        seed = [mp.mpf(int(k == m)) for m in range(4)]
        v = _add(seed, _add(_scale(-2 * mdot(seed, pp) / D, pm), _scale(-2 * mdot(seed, pm) / D, pp)))
        for e in basis:
            v = _add(v, _scale(mdot(v, e), e))
        norm = -mdot(v, v)
        if norm > mp.mpf("1e-20") and len(basis) < 2:
            basis.append(_scale(1 / mp.sqrt(norm), v))
    y = _add(_scale(mp.sqrt(rho) * mp.cos(angle), basis[0]), _scale(mp.sqrt(rho) * mp.sin(angle), basis[1]))
    n = _add(_add(_scale(alpha, pm), _scale(beta, pp)), y)
    offsets = [_add(n, _sub(contour.x[j], xk)) for xk in contour.x]
    X, a = [mdot(m, m) for m in offsets], [2 * mdot(p1, m) for m in offsets]
    length = [mp.sqrt(sum(c * c for c in m)) for m in offsets]
    # the null field of Proposition H: zeros with a < 0 ask for h > 0
    plus = [-X[k] / a[k] for k in range(4) if a[k] < 0]
    minus = [-X[k] / a[k] for k in range(4) if a[k] > 0]
    h = h0 * min(mp.mpf(1), min(length) / delta1)
    if not plus:
        h = -h
    elif minus:
        first, second = (plus, minus) if max(plus) < min(minus) else (minus, plus)
        if not max(first) <= min(second):           # equal only where the line along p1 meets an edge
            raise ArithmeticError("the two groups of zeros are interleaved")
        h *= mp.tanh((max(first) + min(second)) / (2 * width)) * (1 if first is plus else -1)
    d_beta, d_alpha = triangle_gradient(beta, alpha)
    sign = -1 if D > 0 else 1
    V = _add(_add(_scale(sign * contour.kappa * d_beta, pm), _scale(sign * contour.kappa * d_alpha, pp)),
             _scale(contour.nu, y))
    size = mp.sqrt(sum(c * c for c in V))
    if size > v_max:
        V = _scale(v_max / size, V)
    V2, Vp = mdot(V, V), mdot(V, p1)
    return {"X": X[i], "a": a[i], "h": h, "b": -mdot(V, offsets[i]), "V2": V2, "Vp": Vp,
            "K": abs(V2) + 2 * abs(h) * abs(Vp), "d": length[j], "x": _add(contour.x[j], n)}


def displaced_invariant(q: dict, u):
    """x0i^2(x + i U_t) at u = 1 - t, from the data of `cusp_ball_data`."""
    t = 1 - u
    return mp.mpc(q["X"] - u * (u * q["V2"] + 2 * t * q["h"] * q["Vp"]), -2 * u * q["b"] + t * q["h"] * q["a"])
