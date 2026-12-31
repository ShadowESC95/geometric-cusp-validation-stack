"""The double pole of the one-loop box when its four edges have different exponents (NORMALISATION section 7).

The box in D = 4 + 2 eta has the propagator powers 1 + p + a_1, 1 - p + a_2, 1 + p + a_3, 1 - p + a_4. The collinear
integral along the edge (i, i+1) then carries the exponent e_i = eta - a_i - a_(i+1). Lemma E1: when eta and the a_i go
to zero together,

    (s/t)^p s t I / pi^(D/2) -> sin(pi p)/(pi p) * sum over the cusps of 1/(product of the two adjacent exponents).

With every exponent equal to L eta this is 4 sin(pi p)/(pi p)/(L eta)^2: the factor 1/L^2 of the L-loop double pole.
"""


def edge_exponents(a, eta) -> list:
    """e_i = eta - a_i - a_(i+1), i = 1..4 cyclic."""
    if len(a) != 4:
        raise ValueError("give four shifts")
    return [eta - a[i] - a[(i + 1) % 4] for i in range(4)]


def leading_term(p, a, eta):
    """The right side of Lemma E1."""
    import mpmath as mp

    e = edge_exponents(a, eta)
    if min(mp.re(x) for x in e) <= 0:
        raise ValueError("every edge exponent must be positive")
    p = mp.mpmathify(p)
    mean = mp.sinpi(p) / (mp.pi * p) if p else mp.mpf(1)
    return mean * sum(1 / (e[i - 1] * e[i]) for i in range(4))


def box(p, a, eta, s=1.7, t=1.0):
    """The left side, from the one-fold Mellin-Barnes form at s, t > 0 (positive invariants), for |Re p| < 1."""
    import mpmath as mp

    p, eta, s, t = mp.mpmathify(p), mp.mpf(eta), mp.mpf(s), mp.mpf(t)
    nu = [1 + p + a[0], 1 - p + a[1], 1 + p + a[2], 1 - p + a[3]]
    total = sum(nu)
    lam = total - 2 - eta
    low = max(mp.re(-nu[0]), mp.re(-nu[2]))
    high = min(mp.re(nu[1] - lam), mp.re(nu[3] - lam))
    if not max(low, mp.re(-lam)) < min(high, 0):
        raise ValueError("no straight line separates the poles")
    c, half, shift = (low + high) / 2, (high - low) / 2, -mp.im(p)

    def integrand(y):
        w = mp.mpc(c, shift + y)
        return (mp.gamma(-w) * mp.gamma(lam + w) * mp.gamma(nu[0] + w) * mp.gamma(nu[2] + w) * mp.gamma(nu[1] - lam - w)
                * mp.gamma(nu[3] - lam - w) * s ** w * t ** (-lam - w))

    grid = [half * 10 ** k for k in range(40) if half * 10 ** k < 1]
    points = [-40, -10, -3, -1] + [-g for g in reversed(grid)] + [0] + grid + [1, 3, 10, 40]
    norm = mp.gamma(4 + 2 * eta - total)
    for x in nu:
        norm *= mp.gamma(x)
    return (s / t) ** p * s * t * mp.quad(integrand, points) / (2 * mp.pi) / norm


def two_loop_limit(z, eta):
    """g_eta(z) of Lemma H2: F_eta (m1 m3/s)^(-eta) next to the cusp x2 at positive invariants. g_0(z) = log(z)^2 + pi^2."""
    import mpmath as mp

    z, eta = mp.mpf(z), mp.mpf(eta)
    if z <= 0 or not 0 < eta < 0.5:
        raise ValueError("need z > 0 and 0 < eta < 1/2")

    def inner(b):
        return mp.quad(lambda c: (c + b * z) ** (eta - 1) / (1 + c), sorted([0, b * z, 1]) + [mp.inf])

    outer = mp.quad(lambda b: (1 + b) ** (-1 - 2 * eta) * inner(b), [0, 1e-6, 1e-3, 0.1, 1, 10, mp.inf])
    return 2 * mp.gamma(1 - eta) * (1 + z) * outer


def main():
    import mpmath as mp

    with mp.workdps(20):
        for loops in (1, 2, 3):
            k = mp.mpf("1e-4")
            a = [-(loops - 1) * k / 2] * 4                 # every edge exponent is loops * eta
            value = box(mp.mpf("0.3"), a, k) * k ** 2
            print(f"edge exponents {loops} eta: eta^2 box = {mp.nstr(value, 8)}, Lemma E1 {mp.nstr(leading_term(mp.mpf('0.3'), a, k) * k ** 2, 8)}")


if __name__ == "__main__":
    main()
