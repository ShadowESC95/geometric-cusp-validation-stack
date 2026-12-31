"""Lemma TR part 5: a displacement in alpha that separates the zeros and is continuous in the base."""
import numpy as np
import pytest

from geocusp import timelike_base_field as tb


def sample(T, n, seed):
    rng = np.random.default_rng(seed)
    beta = rng.uniform(-0.5, 1.5, n)
    near = rng.integers(0, 3, n // 3)                              # a third of the points next to beta = 0, T, 1
    beta[: n // 3] = np.array([0.0, T, 1.0])[near] + rng.choice([-1, 1], n // 3) * 10 ** rng.uniform(-8, -1, n // 3)
    return beta, rng.normal(size=(n, 2)) * 10 ** rng.uniform(-3, 0.3, (n, 1))


def least_gap(T, beta, y, nu, eps, sign=1.0):
    """min over the kinks alpha = Re alpha_i of U - D; sign = -1 reverses the field (a control)."""
    W_beta, W_y, _ = tb.base_field(T, beta, y)
    _, zero = tb.alpha_zeros(T, beta + 1j * sign * nu * W_beta, y + 1j * sign * nu * W_y, eps)
    signs, slope = np.sign(np.stack([beta, beta, beta - 1, beta - T])), 6 * nu / tb.constants(T)["nu0"]
    gap = np.full(beta.shape, np.inf)
    for at in zero.real:
        up = np.min([np.where(s > 0, z.imag + slope * abs(at - z.real), np.inf) for s, z in zip(signs, zero)], axis=0)
        down = np.max([np.where(s < 0, z.imag - slope * abs(at - z.real), -np.inf) for s, z in zip(signs, zero)], axis=0)
        gap = np.minimum(gap, up - down)
    return gap


@pytest.mark.parametrize("T", [0.3, 0.727])
@pytest.mark.parametrize("eps", [0.0, 0.01])
def test_the_groups_are_separated(T, eps):
    beta, y = sample(T, 20000, 5)
    nu = tb.constants(T)["nu0"] / 2
    assert least_gap(T, beta, y, nu, eps).min() > 0
    rng = np.random.default_rng(6)
    h, lower, upper = tb.displacement(T, beta, y, rng.uniform(-5, 5, beta.shape), nu, eps)
    assert np.all((lower < h) & (h < upper))


def test_the_reversed_field_fails():
    beta, y = sample(0.3, 20000, 5)
    assert least_gap(0.3, beta, y, tb.constants(0.3)["nu0"] / 2, 0.0, sign=-1.0).min() < 0


@pytest.mark.parametrize("T", [0.3, 0.727])
@pytest.mark.parametrize("eps", [0.0, 0.01])
def test_continuous_across_the_planes(T, eps):
    rng, nu = np.random.default_rng(7), tb.constants(T)["nu0"] / 2
    y, alpha = rng.normal(size=(500, 1, 2)) * 0.5, np.linspace(-20, 20, 81)[None, :]
    for plane in (0.0, T, 1.0):
        jump = []
        for d in (1e-4, 1e-6):
            left, right = (tb.displacement(T, np.full((500, 1), plane + s * d), y, alpha, nu, eps)[0] for s in (-1, 1))
            on = tb.displacement(T, np.full((500, 1), plane), y, alpha, nu, eps)[0]
            jump.append(max(abs(left - right).max(), abs(left - on).max()))
        assert jump[1] < 1e-3 and jump[1] < 0.1 * jump[0] + 1e-9


@pytest.mark.parametrize("T", [0.3, 0.727])
def test_the_graph_gives_the_residue_value(T):
    """Over the rotated base the alpha integral along the graph equals the sum of residues.

    The base points are the first four of a fixed sample at which a zero is on the wrong side of the real line. There the
    integral along the real line misses a residue (the control).
    """
    eps, nu = 0.002, tb.constants(T)["nu0"] / 2
    rng = np.random.default_rng(11)
    betas, ys = rng.uniform(0.02, 0.98, 2000), rng.uniform(-0.7, 0.7, (2000, 2))
    W_beta, W_y, _ = tb.base_field(T, betas, ys)
    _, zeros = tb.alpha_zeros(T, betas + 1j * nu * W_beta, ys + 1j * nu * W_y, eps)
    signs = np.sign(np.stack([betas, betas, betas - 1, betas - T]))
    chosen = np.flatnonzero((signs * zeros.imag).min(0) < 0)[:4]
    assert chosen.size == 4
    node, weight = np.polynomial.legendre.leggauss(8)
    for k in chosen:
        rotated = betas[k] + 1j * nu * W_beta[k], ys[k] + 1j * nu * W_y[k]
        a, zero = tb.alpha_zeros(T, *rotated, eps)
        steps = 10 ** np.linspace(-7, 6, 1501)
        grid = np.unique(np.concatenate([zero.real] + [c + sign * steps for c in zero.real for sign in (-1, 1)]))
        exact = tb.alpha_integral(T, *rotated, eps, betas[k] < T)
        error = []
        for h in (tb.displacement(T, betas[k], ys[k], grid, nu, eps)[0], np.zeros(grid.size)):
            point = grid + 1j * h                                  # straight segments between points of the graph
            half = np.diff(point)[:, None] / 2
            alpha = (point[1:] + point[:-1])[:, None] / 2 + half * node
            value = (np.prod([1 / (c * (alpha - z)) for c, z in zip(a, zero)], axis=0) * weight * half).sum()
            error.append(abs(value / exact - 1))
        assert error[0] < 1e-5 and error[1] > 0.01


def test_no_support_without_the_cut_off():
    """Beyond the support of W the height alone does not vanish next to a zero, which is why Proposition TR uses a cut-off."""
    T, eps = 0.3, 0.01
    beta, y = np.array(50.0), np.zeros(2)
    a, zero = tb.alpha_zeros(T, beta, y, eps)
    h, _, _ = tb.displacement(T, beta, y, zero[0].real, tb.constants(T)["nu0"] / 2, eps)
    assert tb.base_field(T, beta, y)[0] == 0 and h < -0.04


def test_guards():
    with pytest.raises(ValueError):
        tb.displacement(0.3, 0.5, np.zeros(2), 0.0, 0.0)
    with pytest.raises(ValueError):
        tb.displacement(0.3, 0.5, np.zeros(2), 0.0, 1.0)
