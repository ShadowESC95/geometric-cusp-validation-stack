"""A direct numerical integral over the contour of docs/GATE_6_CONTOUR.md.

The regulated integral of z^p / prod x0i^2 over the displaced contour
x0 -> x0 + i V(x0), in D = 4 + 2 eta dimensions, is evaluated here from the
field itself: no Feynman parameters, no Mellin-Barnes form, no Stokes theorem.
It is compared with the value the proof gives (GATE_6_CONTOUR section 12 D).

Three things make this possible although the displacement is of order 1e-8.

1. Symmetry. The square lies in the hyperplane y = 0, and the field is
   equivariant under rotations of (y, e), e the extra coordinates. With
   rho^2 = y^2 + e.e the integral is four-dimensional,

       Omega * int dt dx dz int_0^oo drho rho^(2 eta) (1 + i sigma)^(2 eta) det_4 * z^p / prod X_i,

   Omega = 2 pi^((1+2 eta)/2) / Gamma((1+2 eta)/2), where rho -> rho (1 + i sigma)
   is the radial part of the displacement and det_4 the Jacobian of
   (t, x, z, rho) -> (t + i V_t, x + i V_x, z + i V_z, rho (1 + i sigma)).
   This is the reduction of GATE_6_CONTOUR Appendix A.9 with y counted among
   the extra coordinates.

2. The time integral is done first, by a quadrature graded towards the real
   zeros t_i +- r_i of the four invariants. In the variable u with
   t = a + (b - a)/(1 + exp(-2u)) between two consecutive zeros, a pole at
   distance w from the real axis is a feature of unit width however small w
   is, so the trapezoidal rule converges geometrically.

3. What is left is a function of (x, z, rho) that is smooth except at the four
   edges, where it grows like 1/(distance)^2 and is integrable only because
   eta > 0. It is integrated by importance sampling with one channel for each
   edge and one for the rest, on scrambled Sobol points.

Limits. Diagonals spacelike only: with a timelike diagonal the time integral
has a further singularity on an ellipsoid, which this sampler does not treat.
float64 cannot resolve the poles on lines closer than about 1e-4 to an edge
or to its prolongation beyond a cusp; lines closer than 3e-3 are done in
extended precision (numpy longdouble, 80
bits on x86), which holds down to about 1e-6, and lines closer than 3e-6 in
arbitrary precision with the contour of `contour_mp` (a few seconds each;
they carry 5e-5 of the total at eta = 0.45 and about 4e-3 at eta = 0.3).
The result has a statistical error, estimated from independent
randomisations.
"""
from __future__ import annotations

from math import gamma, pi

import numpy as np

from . import feynman_contour as fc

NEAR_EDGE = 3e-3            # lines closer than this to an edge are done in extended precision (nu = 1.5e-7)
DEEP_EDGE = 3e-6            # and closer than this in arbitrary precision, with the contour of contour_mp


def _mdot3(a, b):
    return a[..., 0] * b[..., 0] - a[..., 1] * b[..., 1] - a[..., 2] * b[..., 2]


def _smoothstep(u):
    u = np.clip(u, 0.0, 1.0)
    return u * u * (3 - 2 * u)


def _dphi(t):
    t = np.maximum(t, 0.0)
    return np.where(t <= 1, t * t, 2 * t - 1)


def _det4(M):
    """Determinant of (..., 4, 4) arrays of any float type, by complementary 2x2 minors."""
    a, b, c, d = M[..., 0, :], M[..., 1, :], M[..., 2, :], M[..., 3, :]

    def minor(p, q, i, j):
        return p[..., i] * q[..., j] - p[..., j] * q[..., i]

    return (minor(a, b, 0, 1) * minor(c, d, 2, 3) - minor(a, b, 0, 2) * minor(c, d, 1, 3)
            + minor(a, b, 0, 3) * minor(c, d, 1, 2) + minor(a, b, 1, 2) * minor(c, d, 0, 3)
            - minor(a, b, 1, 3) * minor(c, d, 0, 2) + minor(a, b, 2, 3) * minor(c, d, 0, 1))


def solid_angle(eta: float) -> float:
    """Area of the unit sphere in the 1 + 2 eta dimensions (y, e)."""
    k = 1 + 2 * eta
    return 2 * pi ** (k / 2) / gamma(k / 2)


class ReducedContour:
    """The field of `feynman_contour.Contour` in the coordinates (t, x, z, rho), for arrays of points.

    Works in the float type of the points it is given (float64 or longdouble).
    """

    def __init__(self, contour: fc.Contour):
        if np.any(contour.p[:, 2] != 0) or np.any(contour.x[:, 2] != 0):
            raise ValueError("the square must lie in the hyperplane y = 0")
        keep = [0, 1, 3]
        self.p, self.x = contour.p[:, keep].copy(), contour.x[:, keep].copy()
        self.centre = contour.centre[keep].copy()
        self.c_past, self.c_future = contour.c_past[keep].copy(), contour.c_future[keep].copy()
        self.D = np.array([2 * _mdot3(self.p[(j - 1) % 4], self.p[j]) for j in range(4)])
        self.kappa, self.nu, self.kappa_far = contour.kappa, contour.nu, contour.kappa_far
        self.delta0, self.radius = contour.delta0, contour.radius
        self.s, self.t = float(contour.s), float(contour.t)

    def field(self, P):
        """P: (N, 4) points (t, x, z, rho). Returns V (N, 3) and the radial rate sigma (N,):
        the displacement is (t, x, z) + i V and rho (1 + i sigma)."""
        q, rho = P[:, :3], P[:, 3]
        rho2 = rho * rho
        X = [_mdot3(q - xi, q - xi) - rho2 for xi in self.x]
        y = q - self.centre
        g = _smoothstep(np.sqrt(np.sum(y * y, axis=1) + rho2) / self.radius - 1.0)
        V = np.zeros_like(q)
        sigma = np.zeros(len(P), dtype=P.dtype)
        for j in range(4):
            m = (1 - g) * _smoothstep(np.abs(X[(j + 2) % 4]) / self.delta0 - 1.0)
            pm, pp, D = self.p[(j - 1) % 4], self.p[j], self.D[j]
            yj = q - self.x[j]
            alpha, beta = 2 * _mdot3(yj, pp) / D, 2 * _mdot3(yj, pm) / D
            yperp = yj - alpha[:, None] * pm - beta[:, None] * pp
            l1, l2, l3 = _dphi(-beta), _dphi(alpha), _dphi(beta - alpha - 1)
            frame = -np.sign(D) * self.kappa * ((l3 - l1)[:, None] * pm + (l2 - l3)[:, None] * pp) + self.nu * yperp
            V += m[:, None] * frame
            sigma += m * self.nu
        space = np.sqrt(y[:, 1] ** 2 + y[:, 2] ** 2 + rho2)
        theta = y[:, 0] / np.maximum(space, 1e-300)
        up, down = _smoothstep((theta - 0.25) / 0.25), _smoothstep((-theta - 0.25) / 0.25)
        V += (-self.kappa_far * g)[:, None] * (up[:, None] * (q - self.c_past) + down[:, None] * (q - self.c_future))
        sigma += -self.kappa_far * g * (up + down)
        return V, sigma

    def image(self, P):
        """The displaced points (N, 4), complex, and sigma."""
        V, sigma = self.field(P)
        Z = np.empty((len(P), 4), dtype=np.result_type(P.dtype, np.complex64))
        Z[:, :3] = P[:, :3] + 1j * V
        Z[:, 3] = P[:, 3] * (1 + 1j * sigma)
        return Z, sigma

    def invariants(self, Z):
        return [_mdot3(Z[:, :3] - xi, Z[:, :3] - xi) - Z[:, 3] ** 2 for xi in self.x]

    def integrand(self, P, eta: float, power=0.0, h: float = 1e-6, jacobian: bool = True, logs=None):
        """det_4 (1 + i sigma)^(2 eta) F(z) / prod X_i at the real points P.

        F = z^p, or with `logs` = (c_0, c_1, ...) the polynomial sum c_k log^k z. Here
        z = (s/t) (-X_2)(-X_4) / ((-X_1)(-X_3)) with arg(-X_i) continued from the Feynman
        prescription (Proposition 8), so that z^p = (s/t)^p prod (-X_i)^(-(a_i - 1)),
        a_1 = a_3 = 1 + p, a_2 = a_4 = 1 - p. The Jacobian is a forward difference of the
        field with step h.
        """
        Z, sigma = self.image(P)
        Xs = self.invariants(Z)
        if power == 0 and logs is None:
            weight = 1.0 / (Xs[0] * Xs[1] * Xs[2] * Xs[3])
        else:
            log_minus = []
            for X in Xs:                                  # log(-X), argument in (-pi/2, 3 pi/2]
                a = np.angle(-X)
                log_minus.append(np.log(np.abs(X)) + 1j * np.where(a <= -np.pi / 2, a + 2 * np.pi, a))
            if logs is None:
                weight = np.exp(-(1 + power) * (log_minus[0] + log_minus[2])
                                - (1 - power) * (log_minus[1] + log_minus[3]) + power * np.log(self.s / self.t))
            else:
                log_z = np.log(self.s / self.t) + log_minus[1] + log_minus[3] - log_minus[0] - log_minus[2]
                polynomial = sum(c * log_z ** k for k, c in enumerate(logs))
                weight = polynomial / (Xs[0] * Xs[1] * Xs[2] * Xs[3])
        out = weight * np.exp(2 * eta * np.log1p(1j * sigma))
        if jacobian:
            M = np.empty((len(P), 4, 4), dtype=Z.dtype)
            for b in range(4):
                shifted = P.copy()
                shifted[:, b] += h
                M[:, :, b] = (self.image(shifted)[0] - Z) / h
            out = out * _det4(M)
        return out

    def line_integral(self, Q, eta: float, power=0.0, U: float = 18.0, step: float = 0.1,
                      low: float = -40.0, high: float = 10.0, jacobian: bool = True, logs=None):
        """The integral over t of `integrand` along each line Q[m] = (x, z, rho), rho > 0.

        The eight real zeros t_i +- r_i of the invariants cut the line into seven finite
        intervals and two half-lines. On a finite interval t = a + (b - a)/(1 + exp(-2u)),
        |u| <= U; on a half-line t = b + exp(v) or a - exp(v), low <= v <= high. The
        trapezoidal rule is used in u and v, with steps `step` and 2 `step`.
        """
        M, ft = len(Q), Q.dtype
        r = np.sqrt((Q[:, None, 0] - self.x[None, :, 1]) ** 2 + (Q[:, None, 1] - self.x[None, :, 2]) ** 2
                    + Q[:, None, 2] ** 2)
        b = np.sort(np.concatenate([self.x[None, :, 0] - r, self.x[None, :, 0] + r], axis=1), axis=1)
        u = np.arange(-U, U + step / 2, step).astype(ft)
        e2 = np.exp(-2 * np.abs(u))
        near = e2 / (1 + e2)                              # fraction of the interval to the nearer end
        lo, hi = b[:, :-1, None], b[:, 1:, None]
        length = hi - lo
        t_fin = np.where(u <= 0, lo + length * near, hi - length * near)
        w_fin = length * (2 * near * (1 - near) * step)
        ev = np.exp(np.arange(low, high + step, 2 * step).astype(ft))
        t_right, t_left = b[:, -1:, None] + ev, b[:, :1, None] - ev
        w_inf = np.broadcast_to(ev * 2 * step, t_right.shape)
        t_all = np.concatenate([t_fin.reshape(M, -1), t_left.reshape(M, -1), t_right.reshape(M, -1)], axis=1)
        w_all = np.concatenate([w_fin.reshape(M, -1), w_inf.reshape(M, -1), w_inf.reshape(M, -1)], axis=1)
        n = t_all.shape[1]
        P = np.empty((M * n, 4), dtype=ft)
        P[:, 0] = t_all.ravel()
        P[:, 1:] = np.repeat(Q, n, axis=0)
        values = self.integrand(P, eta, power, jacobian=jacobian, logs=logs).reshape(M, n)
        return np.sum(values * w_all, axis=1)

    def residue_limit(self, Q):
        """The time integral of 1/prod(x0i^2 - i0) on the real line: 2 pi i times the residues at
        t_i + r_i. The contour integral along a line differs from it by terms of the order of
        the derivatives of V; only the integral over all lines is the same."""
        r = np.sqrt((Q[:, None, 0] - self.x[None, :, 1]) ** 2 + (Q[:, None, 1] - self.x[None, :, 2]) ** 2
                    + Q[:, None, 2] ** 2)
        times = self.x[:, 0]
        total = np.zeros(len(Q))
        for i in range(4):
            a = times[i] + r[:, i]
            term = 1.0 / (2 * r[:, i])
            for j in range(4):
                if j != i:
                    term = term / ((a - times[j]) ** 2 - r[:, j] ** 2)
            total += term
        return 2j * np.pi * total


def line_integral_mp(contour: fc.Contour, line, eta: float, power=0.0, logs=None, digits: int = 40,
                     U: float = 32.0, step: float = 0.1, low: float = -75.0, high: float = 10.0) -> complex:
    """The time integral along one line (x, z, rho) in arbitrary precision.

    Same quadrature as `ReducedContour.line_integral`, with the field of `contour_mp.ContourMP`,
    whose edges are null to the working precision. For lines so close to an edge that the zeros
    of the invariants are nearer the real line than extended precision resolves: next to an edge
    they are about nu rho_perp^2 / 2r away. The float64 square is not light-like below 1e-16, so
    there the arbitrary-precision contour is the contour and the float64 one is not.
    """
    import mpmath as mp

    from . import contour_mp as cm

    old = mp.mp.dps
    mp.mp.dps = digits
    try:
        M = cm.ContourMP.from_contour(contour)
        x, z, rho = (mp.mpf(float(v)) for v in line)
        radii = [mp.sqrt((x - c[1]) ** 2 + (z - c[3]) ** 2 + rho * rho) for c in M.x]
        breaks = sorted([c[0] - r for c, r in zip(M.x, radii)] + [c[0] + r for c, r in zip(M.x, radii)])
        h = mp.mpf(10) ** (-digits // 2)
        log_ratio = mp.log(M.s / M.t)

        def image(point):
            v4, ve = M.field([point[0], point[1], mp.mpf(0), point[2]], [point[3]])
            return [point[0] + 1j * v4[0], point[1] + 1j * v4[1], point[2] + 1j * v4[3], point[3] + 1j * ve[0]], ve[0] / point[3]

        def value(t):
            point = [t, x, z, rho]
            Z, sigma = image(point)
            Xs = [(Z[0] - c[0]) ** 2 - (Z[1] - c[1]) ** 2 - (Z[2] - c[3]) ** 2 - Z[3] ** 2 for c in M.x]
            if power == 0 and logs is None:
                weight = 1 / (Xs[0] * Xs[1] * Xs[2] * Xs[3])
            else:
                log_minus = []
                for X in Xs:                              # log(-X), argument in (-pi/2, 3 pi/2]
                    a = mp.arg(-X)
                    log_minus.append(mp.log(abs(X)) + 1j * (a + 2 * mp.pi if a <= -mp.pi / 2 else a))
                if logs is None:
                    weight = mp.exp(-(1 + power) * (log_minus[0] + log_minus[2])
                                    - (1 - power) * (log_minus[1] + log_minus[3]) + power * log_ratio)
                else:
                    log_z = log_ratio + log_minus[1] + log_minus[3] - log_minus[0] - log_minus[2]
                    weight = sum(c * log_z ** k for k, c in enumerate(logs)) / (Xs[0] * Xs[1] * Xs[2] * Xs[3])
            J = mp.matrix(4, 4)
            for b in range(4):
                shifted = list(point)
                shifted[b] += h
                Zb, _ = image(shifted)
                for a in range(4):
                    J[a, b] = (Zb[a] - Z[a]) / h
            return weight * (1 + 1j * sigma) ** (2 * eta) * mp.det(J)

        total = mp.mpc(0)
        count = int(round(2 * U / step))
        for lo, hi in zip(breaks[:-1], breaks[1:]):
            length = hi - lo
            for k in range(count + 1):
                u = -U + k * step
                e2 = mp.exp(-2 * abs(u))
                near = e2 / (1 + e2)
                t = lo + length * near if u <= 0 else hi - length * near
                total += value(t) * length * 2 * near * (1 - near) * step
        v = mp.mpf(low)
        while v <= high + step:
            ev = mp.exp(v)
            total += (value(breaks[-1] + ev) + value(breaks[0] - ev)) * ev * 2 * step
            v += 2 * step
        return complex(total)
    finally:
        mp.mp.dps = old


def jacobian_autodiff(reduced: ReducedContour, P):
    """det_4 at the points P from automatic differentiation of the field (optional package jax).

    `ReducedContour.integrand` uses forward differences; this is the same determinant with exact
    derivatives, for checking them. float64 only.
    """
    import jax

    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp

    p, x, D = jnp.asarray(reduced.p), jnp.asarray(reduced.x), jnp.asarray(reduced.D)
    centre, c_past, c_future = jnp.asarray(reduced.centre), jnp.asarray(reduced.c_past), jnp.asarray(reduced.c_future)

    def dot(a, b):
        return a[0] * b[0] - a[1] * b[1] - a[2] * b[2]

    def step(u):
        u = jnp.clip(u, 0.0, 1.0)
        return u * u * (3 - 2 * u)

    def dphi(t):
        t = jnp.maximum(t, 0.0)
        return jnp.where(t <= 1, t * t, 2 * t - 1)

    def field(point):
        q, rho = point[:3], point[3]
        y = q - centre
        g = step(jnp.sqrt(jnp.sum(y * y) + rho * rho) / reduced.radius - 1.0)
        V, sigma = jnp.zeros(3), 0.0
        for j in range(4):
            opposite = q - x[(j + 2) % 4]
            m = (1 - g) * step(jnp.abs(dot(opposite, opposite) - rho * rho) / reduced.delta0 - 1.0)
            pm, pp = p[(j - 1) % 4], p[j]
            yj = q - x[j]
            alpha, beta = 2 * dot(yj, pp) / D[j], 2 * dot(yj, pm) / D[j]
            l1, l2, l3 = dphi(-beta), dphi(alpha), dphi(beta - alpha - 1)
            frame = (-jnp.sign(D[j]) * reduced.kappa * ((l3 - l1) * pm + (l2 - l3) * pp)
                     + reduced.nu * (yj - alpha * pm - beta * pp))
            V, sigma = V + m * frame, sigma + m * reduced.nu
        theta = y[0] / jnp.sqrt(y[1] ** 2 + y[2] ** 2 + rho * rho)
        up, down = step((theta - 0.25) / 0.25), step((-theta - 0.25) / 0.25)
        V = V - reduced.kappa_far * g * (up * (q - c_past) + down * (q - c_future))
        sigma = sigma - reduced.kappa_far * g * (up + down)
        return jnp.concatenate([V, jnp.array([sigma])])

    P = jnp.asarray(np.asarray(P, dtype=float))
    values = np.asarray(jax.vmap(field)(P))
    J = np.asarray(jax.vmap(jax.jacfwd(field))(P))             # d(V_t, V_x, V_z, sigma) / d(t, x, z, rho)
    rho = np.asarray(P)[:, 3]
    M = np.zeros((len(rho), 4, 4), dtype=complex)
    M[:, :3, :] = 1j * J[:, :3, :]
    M[:, 3, :] = 1j * rho[:, None] * J[:, 3, :]
    for a in range(3):
        M[:, a, a] += 1.0
    M[:, 3, 3] += 1.0 + 1j * values[:, 3]
    return _det4(M)


class Sampler:
    """Importance sampling in (x, z, rho): one channel for each edge, one for the rest.

    Near an edge the function to integrate is about rho_perp^(2 eta - 2) [c + c'/(l + rho_perp)]
    per unit volume, rho_perp the distance to the edge and l the distance along it to the
    nearer cusp. An edge channel samples the distance with density r^(2 eta - 1), or
    r^(2 eta - 1) log(r0/r); the position along the edge uniformly, or with density
    1/(l + r) at either end; and the angle with density close to sin^(2 eta). All densities are
    with respect to dx dz drho.
    """

    def __init__(self, reduced: ReducedContour, eta: float, r0: float = 1.0, s0: float = 1.0,
                 w_global: float = 0.2, uniform_share: float = 0.5, table: int = 20000):
        self.eta, self.r0, self.s0, self.uniform_share = eta, r0, s0, uniform_share
        xz = reduced.x[:, 1:]
        self.A = [xz[j] for j in range(4)]
        self.L = [float(np.linalg.norm(xz[(j + 1) % 4] - xz[j])) for j in range(4)]
        self.e = [(xz[(j + 1) % 4] - xz[j]) / self.L[j] for j in range(4)]
        self.n = [np.array([-e[1], e[0]]) for e in self.e]
        self.c0 = xz.mean(axis=0)
        self.w = np.array([(1 - w_global) / 4] * 4 + [w_global])
        grid = np.linspace(0, pi, table + 1)              # the angle: piecewise constant density
        mass = np.sin(0.5 * (grid[1:] + grid[:-1])) ** (2 * eta)
        self._phi_grid, self._phi_cdf = grid, np.concatenate([[0.0], np.cumsum(mass) / mass.sum()])
        self._phi_density = mass / mass.sum() / (pi / table)

    def _q_end(self, ell, r, L):
        norm = np.log((self.r0 + r) / r) + np.log((L + self.r0 + r) / r)
        return 0.5 * (1 / (np.abs(ell) + r) + 1 / (np.abs(ell - L) + r)) / norm

    def q_edge(self, k: int, Q):
        d = Q[:, :2] - self.A[k]
        ell, u = d @ self.e[k], d @ self.n[k]
        r = np.maximum(np.hypot(u, Q[:, 2]), 1e-300)
        cell = np.clip((np.arctan2(Q[:, 2], u) / pi * len(self._phi_density)).astype(int), 0, len(self._phi_density) - 1)
        L, r0, e2 = self.L[k], self.r0, 2 * self.eta
        inside = (r < r0) & (ell >= -r0) & (ell <= L + r0)
        base = e2 * r ** (e2 - 1) / r0 ** e2
        density = (self.uniform_share * base / (L + 2 * r0)
                   + (1 - self.uniform_share) * base * e2 * np.log(r0 / np.minimum(r, r0)) * self._q_end(ell, r, L))
        return np.where(inside, density * self._phi_density[cell] / r, 0.0)

    def q_global(self, Q):
        d = Q[:, :2] - self.c0
        s = np.sqrt(np.sum(d * d, axis=1) + Q[:, 2] ** 2)
        return 12 / self.s0 ** 3 / (1 + s / self.s0) ** 5 / (2 * pi)

    def q_total(self, Q):
        return sum(self.w[k] * self.q_edge(k, Q) for k in range(4)) + self.w[4] * self.q_global(Q)

    def draw(self, channel: int, n: int, seed):
        """n points of a channel from a scrambled Sobol sequence (n a power of two)."""
        from scipy.special import betaincinv
        from scipy.stats import qmc

        if channel == 4:
            U = np.clip(qmc.Sobol(3, scramble=True, seed=seed).random(n), 1e-15, 1 - 1e-15)
            X = betaincinv(3, 2, U[:, 0])
            s, c, az = self.s0 * X / (1 - X), U[:, 1], 2 * pi * U[:, 2]
            sn = np.sqrt(1 - c * c)
            return np.column_stack([self.c0[0] + s * sn * np.cos(az), self.c0[1] + s * sn * np.sin(az), s * c])
        U = np.clip(qmc.Sobol(7, scramble=True, seed=seed).random(n), 1e-15, 1 - 1e-15)
        k, r0, L, e2 = channel, self.r0, self.L[channel], 2 * self.eta
        uniform = U[:, 0] < self.uniform_share
        r = np.maximum(r0 * np.where(uniform, U[:, 1], U[:, 1] * U[:, 2]) ** (1 / e2), 1e-300)
        phi = np.interp(U[:, 3], self._phi_cdf, self._phi_grid)
        left, right = np.log((r0 + r) / r), np.log((L + r0 + r) / r)
        go_left = U[:, 4] < left / (left + right)
        reach = np.where(go_left, r0, L + r0)
        offset = r * (((reach + r) / r) ** U[:, 5] - 1)
        ell = np.where(go_left, -offset, offset)
        ell = np.where(U[:, 6] < 0.5, ell, L - ell)
        ell = np.where(uniform, -r0 + (L + 2 * r0) * U[:, 5], ell)
        xz = self.A[k] + ell[:, None] * self.e[k] + (r * np.cos(phi))[:, None] * self.n[k]
        return np.column_stack([xz, r * np.sin(phi)])

    def edge_distance(self, Q):
        """Distance from (x, z, rho) to the nearest edge segment."""
        best = np.full(len(Q), np.inf)
        for k in range(4):
            d = Q[:, :2] - self.A[k]
            foot = self.A[k] + np.clip(d @ self.e[k], 0, self.L[k])[:, None] * self.e[k]
            best = np.minimum(best, np.sqrt(np.sum((Q[:, :2] - foot) ** 2, axis=1) + Q[:, 2] ** 2))
        return best


def _line_distance(sampler: Sampler, Q):
    """Distance from (x, z, rho) to the nearest of the four full lines through the edges."""
    best = np.full(len(Q), np.inf)
    for k in range(4):
        best = np.minimum(best, np.hypot((Q[:, :2] - sampler.A[k]) @ sampler.n[k], Q[:, 2]))
    return best


def _replicate(args):
    """One randomisation: per line, the distance to the nearest edge and the weighted value."""
    contour, eta, power, lines, seed, step, chunk, logs = args
    reduced = ReducedContour(contour)
    sampler = Sampler(reduced, eta)
    norm = eta ** 2 * reduced.s * reduced.t / (-1j * pi ** (2 + eta) * (-reduced.t) ** eta) * solid_angle(eta)
    extended = np.finfo(np.longdouble).eps < 1e-18
    # the poles next to an edge lie nu rho_perp^2 / 2r from the real line: scale the threshold with nu
    scale = float(np.clip(np.sqrt(1.5e-7 / reduced.nu), 1.0, 30.0))
    near_edge = NEAR_EDGE * scale
    deep_edge = (DEEP_EDGE if extended else 0.1 * NEAR_EDGE) * scale     # below this: arbitrary precision
    seeds = [np.random.default_rng(child) for child in np.random.SeedSequence(seed).spawn(5)]
    distances, values = [], []
    for channel in range(5):
        Q = sampler.draw(channel, lines, seeds[channel])
        distance = sampler.edge_distance(Q)
        # the arithmetic is chosen by the distance to the full null lines: two zeros on the same
        # side also come close together next to the prolongation of an edge beyond a cusp
        precision = np.minimum(distance, _line_distance(sampler, Q))
        value = np.empty(lines, dtype=complex)
        far = np.flatnonzero(precision >= (near_edge if extended else deep_edge))
        for i in range(0, len(far), chunk):
            pick = far[i:i + chunk]
            value[pick] = reduced.line_integral(Q[pick], eta, power, step=step, logs=logs)
        close = np.flatnonzero((precision < near_edge) & (precision >= deep_edge)) if extended else np.arange(0)
        for i in range(0, len(close), chunk):
            pick = close[i:i + chunk]
            value[pick] = reduced.line_integral(Q[pick].astype(np.longdouble), eta, power, U=26.0, step=step,
                                                low=-55.0, logs=logs).astype(complex)
        for pick in np.flatnonzero(precision < deep_edge):
            value[pick] = line_integral_mp(contour, Q[pick], eta, power, logs)
        distances.append(distance)
        values.append(value * Q[:, 2] ** (2 * eta) / sampler.q_total(Q) * norm * (sampler.w[channel] * 5))
    return np.concatenate(distances), np.concatenate(values)


def _paired_replicate(args):
    """One randomisation of the paired comparison: the same lines three ways."""
    contour, eta, lines, seed, step, chunk = args
    reduced = ReducedContour(contour)
    sampler = Sampler(reduced, eta)
    norm = eta ** 2 * reduced.s * reduced.t / (-1j * pi ** (2 + eta) * (-reduced.t) ** eta) * solid_angle(eta)
    near_edge = NEAR_EDGE * float(np.clip(np.sqrt(1.5e-7 / reduced.nu), 1.0, 30.0))
    seeds = [np.random.default_rng(child) for child in np.random.SeedSequence(seed).spawn(5)]
    sums = np.zeros(3, dtype=complex)
    for channel in range(5):
        Q = sampler.draw(channel, lines, seeds[channel])
        far = np.flatnonzero(np.minimum(sampler.edge_distance(Q), _line_distance(sampler, Q)) >= near_edge)
        weight = Q[far, 2] ** (2 * eta) / sampler.q_total(Q[far]) * norm * (sampler.w[channel] * 5)
        full, bare = np.empty(len(far), dtype=complex), np.empty(len(far), dtype=complex)
        for i in range(0, len(far), chunk):
            pick = slice(i, i + chunk)
            full[pick] = reduced.line_integral(Q[far[pick]], eta, step=step)
            bare[pick] = reduced.line_integral(Q[far[pick]], eta, step=step, jacobian=False)
        limit = reduced.residue_limit(Q[far])
        sums += [np.sum(full * weight), np.sum((full - limit) * weight), np.sum((bare - limit) * weight)]
    return sums / (5 * lines)


def paired_comparison(contour: fc.Contour | None = None, eta: float = 0.45, lines_per_channel: int = 256,
                      replicates: int = 8, seed: int = 0, processes: int = 1, scale: float = 1.0,
                      step: float = 0.1) -> dict:
    """Does the integral over the contour depend on the displacement? A paired comparison.

    `direct_integral` has a statistical error of 1e-3 or so and cannot see the displacement,
    whose effect on a line is 1e-6 of a residue. Here the same lines are integrated three ways
    and only differences are averaged, so the sampling error cancels: over the displaced
    contour with its Jacobian; over the displaced contour without the Jacobian; and as the
    residue sum of the integrand with -i0 on the real line. If the contour is admissible the
    first and the third have the same integral over all lines (Stokes), and the second does not.
    `scale` multiplies the frame-field constants kappa and nu, to make the displacement large
    (scale > 1 is not covered by the certificate). Weight 1, spacelike diagonals, and lines at
    least NEAR_EDGE from the edges and their prolongations, in float64.
    """
    contour = fc.Contour(region="--") if contour is None else contour
    if contour.region != "--":
        raise ValueError("spacelike diagonals only")
    if not 0 < eta < 0.5:
        raise ValueError("need 0 < eta < 1/2")
    if replicates < 2 or lines_per_channel < 1 or processes < 1 or not scale > 0:
        raise ValueError("need at least two replicates and positive lines, processes and scale")
    scaled = fc.Contour(kappa=contour.kappa * scale, nu=contour.nu * scale, kappa_far=contour.kappa_far,
                        delta0=contour.delta0, radius=contour.radius, tau0=contour.tau0,
                        angle=contour.angle, region=contour.region)
    lines = 1 << int(np.ceil(np.log2(lines_per_channel)))
    jobs = [(scaled, eta, lines, [seed, r], step, 12) for r in range(replicates)]
    if processes > 1:
        from concurrent.futures import ProcessPoolExecutor

        with ProcessPoolExecutor(processes) as pool:
            rows = np.array(list(pool.map(_paired_replicate, jobs)))
    else:
        rows = np.array([_paired_replicate(job) for job in jobs])
    mean = rows.mean(axis=0)
    error = np.sqrt((rows.real.var(axis=0, ddof=1) + rows.imag.var(axis=0, ddof=1)) / replicates)
    size = abs(mean[0])
    pair = lambda k: {"relative": [float(mean[k].real / size), float(mean[k].imag / size)],
                      "error": float(error[k] / size), "in_errors": float(abs(mean[k]) / error[k])}
    return {"eta": eta, "scale": scale, "kappa": scaled.kappa, "nu": scaled.nu, "lines": int(replicates * 5 * lines),
            "certificate": bool(fc.certificate(scaled)["all"]),
            "value_away_from_edges": [float(mean[0].real), float(mean[0].imag)], "value_error": float(error[0]),
            "contour_minus_residue_sum": pair(1), "without_jacobian_minus_residue_sum": pair(2)}


def exact_value(eta: float, ratio: float, power=0.0, logs=None, points: int = 16, radius: float = 0.2) -> complex:
    """What the proof gives: N_eta(p; s/t) from the Mellin-Barnes form, or for a polynomial in
    log z the sum of c_k d^k N_eta / dp^k at p = 0 (Cauchy's formula on a circle)."""
    import mpmath as mp

    from . import lorentzian_edges as le

    if logs is None:
        return complex(le.regulated_double_pole_complex(power, eta, ratio, 0.0))
    samples = [le.regulated_double_pole_complex(radius * mp.expjpi(mp.mpf(2 * m) / points), eta, ratio, 0.0)
               for m in range(points)]
    total = mp.mpc(0)
    for k, c in enumerate(logs):
        if c != 0:
            mean = sum(f * mp.expjpi(-mp.mpf(2 * m * k) / points) for m, f in enumerate(samples)) / points
            total += c * mp.factorial(k) * mean / mp.mpf(radius) ** k
    return complex(total)


def direct_integral(contour: fc.Contour | None = None, eta: float = 0.45, power=0.0,
                    lines_per_channel: int = 256, replicates: int = 4, seed: int = 0,
                    processes: int = 1, step: float = 0.1, logs=None) -> dict:
    """eta^2 s t I_eta[F] from a numerical integral over the contour itself, F = z^p or, with
    `logs` = (c_0, c_1, ...), the polynomial sum c_k log^k z (then `power` must be 0).

    I_eta is the regulated integral of F(z) / prod x0i^2 over the contour with the measure
    d^D x0 / (-i pi^(D/2)), D = 4 + 2 eta, in units |t| = 1; the proof gives the Mellin-Barnes
    function N_eta(p; s/t) for z^p, returned as "exact". Each replicate uses
    5 * lines_per_channel lines (rounded up to a power of two per channel) on independently
    scrambled Sobol points; "error" is the standard error of the mean over the replicates.
    One line costs about 15 ms; a statistical error of 0.05 per cent took 2 * 10^5 lines.
    """
    contour = fc.Contour(region="--") if contour is None else contour
    if contour.region != "--":
        raise ValueError("spacelike diagonals only: with a timelike diagonal the time integral is "
                         "singular on an ellipsoid, which this sampler does not treat")
    if not 0 < eta < 0.5:
        raise ValueError("need 0 < eta < 1/2")
    if not abs(complex(power).real) < eta:
        raise ValueError("need |Re p| < eta for convergence on the contour (Proposition 8)")
    if replicates < 2:
        raise ValueError("at least two replicates are needed for an error estimate")
    if lines_per_channel < 1 or processes < 1:
        raise ValueError("lines_per_channel and processes must be positive")
    if logs is not None:
        logs = tuple(float(c) for c in logs)
        if power != 0 or not 1 <= len(logs) <= 7:
            raise ValueError("with logs give power = 0 and between one and seven coefficients")
    lines = 1 << int(np.ceil(np.log2(lines_per_channel)))
    power = complex(power)
    power = power.real if power.imag == 0 else power
    jobs = [(contour, eta, power, lines, [seed, r], step, 12, logs) for r in range(replicates)]
    if processes > 1:
        from concurrent.futures import ProcessPoolExecutor

        with ProcessPoolExecutor(processes) as pool:
            results = list(pool.map(_replicate, jobs))
    else:
        results = [_replicate(job) for job in jobs]
    means = np.array([value.mean() for _, value in results])
    mean = means.mean()
    error = float(np.sqrt((means.real.var(ddof=1) + means.imag.var(ddof=1)) / replicates))
    exact = exact_value(eta, contour.s / contour.t, power, logs)
    distance = np.concatenate([d for d, _ in results])
    value = np.concatenate([v for _, v in results]) / (replicates * 5 * lines)
    bins = []
    for low, high in ((0.0, 1e-6), (1e-6, 1e-4), (1e-4, 1e-2), (1e-2, np.inf)):
        pick = (distance >= low) & (distance < high)
        bins.append({"edge_distance": [low, high if np.isfinite(high) else None], "lines": int(pick.sum()),
                     "contribution": [float(value[pick].sum().real), float(value[pick].sum().imag)]})
    return {"eta": eta, "power": [power.real, power.imag] if isinstance(power, complex) else [power, 0.0],
            "logs": list(logs) if logs is not None else None,
            "ratio": float(contour.s / contour.t), "lines": int(replicates * 5 * lines), "replicates": replicates,
            "value": [float(mean.real), float(mean.imag)], "error": error,
            "exact": [exact.real, exact.imag],
            "difference_in_errors": float(abs(mean - exact) / error) if error > 0 else float("inf"),
            "relative_difference": float(abs(mean - exact) / abs(exact)),
            "replicate_values": [[float(m.real), float(m.imag)] for m in means],
            "by_edge_distance": bins,
            "extended_precision_near_edges": bool(np.finfo(np.longdouble).eps < 1e-18)}
