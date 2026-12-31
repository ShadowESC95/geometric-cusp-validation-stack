"""A complex rotation of the slice base that separates the timelike pinch and keeps the edges (Lemma TR).

Setting (GATE_6_GLOBAL section 7, timelike diagonal): x13^2 = 1, x24^2 = -T with 0 < T < 1, and
x0 = x2 + alpha p1 + beta p2 + y. On the line of alpha over b = (beta, y) write x0i^2 = a_i alpha + C_i. Over real b
the zeros of x01^2 and x03^2 pinch the line from opposite sides on the sphere |b - (1/2, 0)| = 1/2. The field W below is
a sum of dilations about the three points of that sphere where the edges end, with non-negative coefficients. Over the
base b + i nu W(b), 0 < nu < nu0 and 0 < beta < 1, no zero with a_i > 0 meets one with a_j < 0, except on the edges.

The two groups are separated from each other. They are not on the two sides of the real line: a contour in alpha still
has to be displaced, by a graph whose slope is at most 6 nu/nu0 for nu <= nu0/2 (part 4 of the lemma, required_slope). Part 5 gives such a
graph that is continuous in the base (displacement).

Dilations about the vertices as building blocks for a contour are those of Gong, Nagy and Soper (arXiv:0812.3686).
"""

import numpy as np

pi = np.pi


def smooth_step(x):
    """A smooth step: 0 for x <= 0, 1 for x >= 1."""
    x = np.clip(x, 0.0, 1.0)
    low, high = np.exp(-1 / np.maximum(x, 1e-300)), np.exp(-1 / np.maximum(1 - x, 1e-300))
    return low / (low + high)


def constants(T: float) -> dict:
    """r1 (the radius round the edge (2,3) inside which b4 is not used), nu0 (the bound on nu) and |y4|."""
    if not 0 < T < 1:
        raise ValueError("need 0 < T < 1")
    r1 = 0.25 * min(np.sqrt(v * (1 - v)) for v in (0.75 * T, T + 0.25 * (1 - T)))
    y4 = np.sqrt(T * (1 - T))
    return {"r1": r1, "nu0": r1 / (r1 + y4), "y4": y4}


def base_field(T: float, beta, y):
    """W = c (h1 (b - b1) + h3 (b - b3) + h4 (b - b4)) with b1 = (0,0), b3 = (1,0), b4 = (T, y4).

    y has the transverse components on its last axis, in any number (the extra dimensions included); y4 is along the
    first. Returns (W_beta, W_y, coefficients h1, h3, h4 with the cut-off c included).
    """
    k = constants(T)
    beta, y = np.asarray(beta, float), np.asarray(y, float)
    size = np.sqrt((y * y).sum(-1))
    h1 = 1 - smooth_step((beta - T / 4) / (T / 2))
    h3 = smooth_step((beta - T - (1 - T) / 4) / ((1 - T) / 2))
    h4 = (1 - h1) * (1 - h3) * smooth_step((size - k["r1"]) / k["r1"])
    c = 1 - smooth_step((np.sqrt((beta - 0.5) ** 2 + size ** 2) - 0.55) / 0.35)
    h1, h3, h4 = c * h1, c * h3, c * h4
    W_y = (h1 + h3 + h4)[..., None] * y
    W_y[..., 0] -= h4 * k["y4"]
    return h1 * beta + h3 * (beta - 1) + h4 * (beta - T), W_y, (h1, h3, h4)


def pair_functions(T: float, beta, y, eps: float = 0.0) -> dict:
    """f_ij = a_i C_j - a_j C_i with C_i -> C_i - i eps, for the pairs that can lie on opposite sides."""
    y4 = np.sqrt(T * (1 - T))
    square = lambda shift: (y[..., 0] - shift) ** 2 + (y[..., 1:] ** 2).sum(-1)
    rho, d14, d34 = square(0.0), square(beta * y4 / T), square((1 - beta) * y4 / (1 - T))
    ie = 1j * eps
    return {(1, 3): beta * (1 - beta) - rho - ie, (2, 3): -rho - ie, (1, 4): -T * d14 - ie * T,
            (2, 4): -T * d14 - beta * (T - beta) - ie * T, (3, 4): (1 - T) * d34 + ie * (1 - T)}


def alpha_integral(T: float, beta, y, eps: float, below_T: bool):
    """The integral over alpha of 1/prod(x0i^2 - i eps) as a sum of residues, for 0 < Re beta < T or T < Re beta < 1.

    Over a rotated base this is the integral along a line that keeps the two groups apart, not along the real line.
    """
    f = pair_functions(T, beta, y, eps)
    if below_T:
        return 2j * pi * (1 / (f[2, 3] * f[2, 4]) - 1 / (f[1, 3] * f[1, 4]))
    return -2j * pi * (1 - beta) ** 2 / (f[1, 3] * f[2, 3] * f[3, 4])


def alpha_zeros(T: float, beta, y, eps: float = 0.0):
    """(a_i, alpha_i), i = 1..4 on the first axis: x0i^2 - i eps = a_i (alpha - alpha_i)."""
    y4 = np.sqrt(T * (1 - T))
    rho, rho4 = (y ** 2).sum(-1), (y[..., 0] - y4) ** 2 + (y[..., 1:] ** 2).sum(-1)
    a = np.stack([beta, beta, beta - 1, beta - T])
    return a, (1j * eps - np.stack([beta - rho, -rho, -rho, T * (beta - T) - rho4])) / a


def required_slope(T: float, beta, y, nu: float, eps: float = 0.0):
    """The largest slope that a graph alpha + i h(alpha) needs over the rotated base to pass between the two groups.

    Not defined on the planes beta = 0, T, 1, where a zero is at infinity.
    """
    if np.any((np.asarray(beta) == 0) | (np.asarray(beta) == T) | (np.asarray(beta) == 1)):
        raise ValueError("beta = 0, T, 1: a zero is at infinity")
    W_beta, W_y, _ = base_field(T, beta, y)
    _, zero = alpha_zeros(T, beta + 1j * nu * W_beta, y + 1j * nu * W_y, eps)
    a, _ = alpha_zeros(T, beta, y)
    slope = np.zeros(np.shape(beta))
    for i in range(4):
        for j in range(4):
            excess = np.where((a[i] > 0) & (a[j] < 0), zero[j].imag - zero[i].imag, 0.0)
            slope = np.maximum(slope, np.maximum(excess, 0) / np.maximum(abs(zero[j].real - zero[i].real), 1e-300))
    return slope


def displacement(T: float, beta, y, alpha, nu: float, eps: float = 0.0, height: float = 0.05):
    """The height h of part 5 of Lemma TR: the graph alpha + i h separates the two groups over b + i nu W(b).

    For 0 < nu <= nu0/2 (nu = 0 is allowed with eps > 0). beta, y (without its last axis) and alpha broadcast.
    U is the least of the upward cones, of slope 6 nu/nu0, over the zeros with a_i > 0, D the greatest of the downward
    ones over those with a_j < 0, and h is 0 moved into [D + g, U - g], g = min((U - D)/4, height). It is continuous in the
    base, also across beta = 0, T, 1, where a zero is at infinity and is left out. Returns (h, D, U).

    Proposition TR multiplies h by a cut-off in the base: beyond the support of W, h alone does not vanish.
    """
    nu0 = constants(T)["nu0"]
    if not 0 <= nu <= nu0 / 2 or (nu == 0 and eps <= 0):
        raise ValueError("need 0 < nu <= nu0/2, or nu = 0 with eps > 0")
    beta, y, alpha = np.asarray(beta, float), np.asarray(y, float), np.asarray(alpha, float)
    W_beta, W_y, _ = base_field(T, beta, y)
    with np.errstate(divide="ignore", invalid="ignore"):
        _, zero = alpha_zeros(T, beta + 1j * nu * W_beta, y + 1j * nu * W_y, eps)
    signs = np.sign(np.stack([beta, beta, beta - 1, beta - T]))
    slope = 6 * nu / nu0 if nu else 1.0                     # at nu = 0 the zeros are at +-i eps/|a_i|: any slope will do
    shape = np.broadcast_shapes(beta.shape, y.shape[:-1], alpha.shape)
    upper, lower = np.full(shape, np.inf), np.full(shape, -np.inf)
    for sign, z in zip(signs, zero):
        z = np.where(sign == 0, 0, z)
        cone = slope * abs(alpha - z.real)
        upper = np.where(sign > 0, np.minimum(upper, z.imag + cone), upper)
        lower = np.where(sign < 0, np.maximum(lower, z.imag - cone), lower)
    gap = np.minimum((upper - lower) / 4, height)
    return np.minimum(np.maximum(0.0, lower + gap), upper - gap), lower, upper


def _panels(breaks, n: int):
    x, w = np.polynomial.legendre.leggauss(n)
    breaks = np.unique(np.round(breaks, 14))
    a, b = breaks[:-1, None], breaks[1:, None]
    return ((a + b) / 2 + (b - a) / 2 * x).ravel(), ((b - a) / 2 * w).ravel()


def base_integral(T: float, eps: float, nu: float = 0.0, n: int = 6, angles: int = 48) -> complex:
    """The four-dimensional integral of 1/prod(x0i^2 - i eps), up to a constant, over the base b + i nu W(b).

    By Stokes it does not depend on nu for 0 <= nu < nu0 (Lemma TR). Meant for eps of order 0.02 or more.
    """
    if eps <= 0:
        raise ValueError("need eps > 0 (at eps = 0 the edges give divergences)")
    r1 = constants(T)["r1"]
    g = np.array([1e-3, 1e-2, 3e-2, 0.1])
    left, right = g[g < T / 3], g[g < (1 - T) / 3]
    steps = np.array([0.25, 0.4, 0.5, 0.6, 0.75])
    betas, w_beta = _panels(np.concatenate([[0, T, 1], left, T - left, T + right, 1 - right, T * steps, T + (1 - T) * steps]), n)
    phi = (np.arange(angles) + 0.5) * pi / angles
    inner, w_inner = _panels(np.linspace(0, 1, 5), n)
    total = 0j
    for beta, weight in zip(betas, w_beta):
        rs = np.sqrt(beta * (1 - beta))
        near = rs * np.array([0.03, 0.1, 0.3])
        breaks = np.concatenate([[0, 0.01, 0.03, rs], r1 * np.array([1, 1.25, 1.5, 1.75, 2]), np.arange(0.1, 1.01, 0.1), rs - near, rs + near])
        r, w_r = _panels(breaks[(breaks >= 0) & (breaks <= 1)], n)
        r, w_r = np.concatenate([r, 1 / inner]), np.concatenate([w_r, w_inner / inner ** 2])
        R, P = np.meshgrid(r, phi, indexing="ij")
        y, B = np.stack([R * np.cos(P), R * np.sin(P)], -1), np.full(R.shape, beta)
        if nu:
            h, J = 1e-5, np.empty(R.shape + (3, 3), complex)
            for j in range(3):
                e = h * np.eye(3)[j]
                up, down = base_field(T, B + e[0], y + e[1:]), base_field(T, B - e[0], y - e[1:])
                J[..., 0, j] = (j == 0) + 1j * nu * (up[0] - down[0]) / (2 * h)
                J[..., 1:, j] = np.eye(3)[j][1:] + 1j * nu * (up[1] - down[1]) / (2 * h)
            W_beta, W_y, _ = base_field(T, B, y)
            value = alpha_integral(T, B + 1j * nu * W_beta, y + 1j * nu * W_y, eps, beta < T) * np.linalg.det(J)
        else:
            value = alpha_integral(T, B, y, eps, beta < T)
        total += weight * (value * (w_r * r)[:, None]).sum() * 2 * pi / angles
    return complex(total)


def main():
    for T in (0.3, 0.727):
        k = constants(T)
        real = base_integral(T, 0.05)
        rotated = base_integral(T, 0.05, 0.8 * k["nu0"])
        wrong = base_integral(T, 0.05, -0.8 * k["nu0"])
        print(f"T={T} nu0={k['nu0']:.3f} real base {real:.6f}, rotated {abs(rotated / real - 1):.1e}, "
              f"wrong sign {abs(wrong / real - 1):.1e}")


if __name__ == "__main__":
    main()
