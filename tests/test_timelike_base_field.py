"""Lemma TR: a rotation of the slice base for a timelike diagonal (GATE_6_GLOBAL section 7)."""

import numpy as np
import pytest

from geocusp import timelike_base_field as tb

SQUARES = [0.1, 0.3, 0.727, 0.9]


def _marked(T):
    return np.array([[0, 0], [1, 0], [T, np.sqrt(T * (1 - T))]])


def _random_base(T, rng, n, transverse=3):
    """Real base points, a third each: anywhere, near the pinch sphere, near the three marked points."""
    beta, y = rng.uniform(0, 1, n), rng.uniform(-0.8, 0.8, (n, transverse))
    u = rng.normal(size=(n, transverse + 1))
    u /= np.linalg.norm(u, axis=1)[:, None]
    small = 10.0 ** rng.uniform(-7, -1, n)
    marked = _marked(T)[rng.integers(0, 3, n)]
    kind = rng.integers(0, 3, n)
    sphere = (0.5 + rng.choice([-1, 1], n) * small)[:, None] * u
    beta = np.where(kind == 1, 0.5 + sphere[:, 0], np.where(kind == 2, marked[:, 0] + small * u[:, 0], beta))
    near = small[:, None] * u[:, 1:]
    near[:, 0] += marked[:, 1]
    y = np.where((kind == 1)[:, None], sphere[:, 1:], np.where((kind == 2)[:, None], near, y))
    keep = (beta > 0) & (beta < 1)
    return beta[keep], y[keep]


def _bounds_hold(T, field, seed=4):
    """The bounds of Lemma TR part 3 for a field (T, beta, y) -> (W_beta, W_y, h), each on its range of beta."""
    rng = np.random.default_rng(seed)
    beta, y = _random_base(T, rng, 60_000)
    k = tb.constants(T)
    W_beta, W_y, h = field(T, beta, y)
    real = {p: abs(f) for p, f in tb.pair_functions(T, beta, y).items()}
    low, high = beta < T, beta > T
    failed = set()
    for fraction in (0.1, 0.98):
        nu = fraction * k["nu0"]
        f = {p: abs(v) for p, v in tb.pair_functions(T, beta + 1j * nu * W_beta, y + 1j * nu * W_y).items()}
        floor = {(1, 4): 1 - nu ** 2, (2, 4): 1 - nu ** 2, (3, 4): 1 - nu ** 2, (2, 3): 1 - fraction ** 2}
        for pair, side in (((1, 4), low), ((2, 4), low), ((3, 4), high), ((2, 3), low | high)):
            m = side & (real[pair] > 1e-10)                     # below this, rounding in y - y_c dominates
            assert m.sum() > 5000
            if not np.all(f[pair][m] >= floor[pair] * real[pair][m] * (1 - 1e-6)):
                failed.add(pair)
        for eps in (1e-6, 1e-2):
            f13 = tb.pair_functions(T, beta + 1j * nu * W_beta, y + 1j * nu * W_y, eps)[1, 3]
            if not np.all(abs(f13) >= eps / np.sqrt(1 + nu ** 2) * (1 - 1e-6)):
                failed.add((1, 3))
    return failed


@pytest.mark.parametrize("T", SQUARES)
def test_pair_functions_against_the_propagators(T):
    """f_ij from a_i and C_i of the four propagators, at complex base points."""
    rng = np.random.default_rng(3)
    beta = rng.uniform(0, 1, 50) + 1j * rng.normal(size=50)
    y = rng.normal(size=(50, 3)) + 1j * rng.normal(size=(50, 3))
    y4, eps = np.array([np.sqrt(T * (1 - T)), 0, 0]), 0.01
    square = lambda alpha, i: {1: (alpha + 1) * beta - (y * y).sum(-1), 2: alpha * beta - (y * y).sum(-1),
                               3: alpha * (beta - 1) - (y * y).sum(-1),
                               4: (alpha + T) * (beta - T) - ((y - y4) ** 2).sum(-1)}[i] - 1j * eps
    C = {i: square(0.0, i) for i in range(1, 5)}
    a = {i: square(1.0, i) - C[i] for i in range(1, 5)}
    for (i, j), f in tb.pair_functions(T, beta, y, eps).items():
        np.testing.assert_allclose(f, a[i] * C[j] - a[j] * C[i], rtol=1e-11, atol=1e-11)
    slopes, zeros = tb.alpha_zeros(T, beta, y, eps)
    for i in range(1, 5):
        np.testing.assert_allclose(slopes[i - 1], a[i], atol=1e-12)
        np.testing.assert_allclose(square(zeros[i - 1], i), 0, atol=1e-9)


@pytest.mark.parametrize("T", SQUARES)
def test_no_opposite_zeros_meet_over_the_rotated_base(T):
    """Lemma TR part 3, with three transverse directions, and part 2: W is tangent to the planes."""
    assert _bounds_hold(T, tb.base_field) == set()
    rng = np.random.default_rng(6)
    for plane in (0.0, T, 1.0):
        assert np.all(tb.base_field(T, np.full(500, plane), rng.uniform(-1, 1, (500, 3)))[0] == 0)


@pytest.mark.parametrize("T", [0.3, 0.727])
def test_other_fields_fail_the_bounds(T):
    """Controls. The reversed field crosses the pinch; the plain rotation of y meets the edges (1,4) and (3,4)."""
    def reversed_field(T, beta, y):
        W_beta, W_y, h = tb.base_field(T, beta, y)
        return -W_beta, -W_y, h

    assert _bounds_hold(T, reversed_field) == {(1, 3)}
    assert {(1, 4), (3, 4)} <= _bounds_hold(T, lambda T, beta, y: (0 * beta, y, None))


@pytest.mark.parametrize("T", SQUARES)
def test_the_field_points_outwards_on_the_pinch_sphere(T):
    """2 q.W = sum of h_k |b - b_k|^2 on the sphere, positive off the marked points (it is 0 for W = 0)."""
    rng = np.random.default_rng(5)
    u = rng.normal(size=(100_000, 3))
    u /= 2 * np.linalg.norm(u, axis=1)[:, None]
    beta, y = 0.5 + u[:, 0], u[:, 1:]
    W_beta, W_y, h = tb.base_field(T, beta, y)
    distance = [(beta - c) ** 2 + (y[:, 0] - d) ** 2 + y[:, 1] ** 2 for c, d in _marked(T)]
    q_W = u[:, 0] * W_beta + (y * W_y).sum(-1)
    np.testing.assert_allclose(2 * q_W, sum(a * b for a, b in zip(h, distance)), atol=1e-14)
    assert np.min(q_W / np.minimum.reduce(distance)) > 0.1


@pytest.mark.parametrize("T", SQUARES)
def test_the_slope_in_alpha_is_bounded_and_not_zero(T):
    """Part 4: the slope is at most 5.5 nu/nu0. A displacement is needed: zeros do lie on the wrong side of the real line."""
    rng = np.random.default_rng(7)
    beta, y = _random_base(T, rng, 60_000)
    k = tb.constants(T)
    away = np.minimum.reduce([abs(beta), abs(beta - T), abs(1 - beta)] + [abs(f) for f in tb.pair_functions(T, beta, y).values()])
    beta, y = beta[away > 1e-9], y[away > 1e-9]
    assert k["nu0"] <= 0.2 and beta.size > 20_000
    for a in tb.alpha_zeros(T, beta, y)[0]:
        assert np.all(abs(tb.base_field(T, beta, y)[0]) <= 3 * abs(a))
    for fraction in (0.02, 0.5):
        nu = fraction * k["nu0"]
        for eps in (0.0, 1e-3):
            assert tb.required_slope(T, beta, y, nu, eps).max() <= 5.5 * fraction
        assert tb.required_slope(T, beta, y, nu).max() > nu
        W_beta, W_y, _ = tb.base_field(T, beta, y)
        zero = tb.alpha_zeros(T, beta + 1j * nu * W_beta, y + 1j * nu * W_y)[1]
        side = np.sign(tb.alpha_zeros(T, beta, y)[0])
        assert np.all((zero.imag * side < -1e-9).mean(1) > 0.002)


def test_the_integral_does_not_change_and_the_wrong_sign_does():
    """The corollary at eps = 0.05. The control has the wrong sign and the same size.

    This test does not see everything: at this eps a plain rotation of y also passes. The pointwise tests see that.
    """
    T = 0.727
    nu0 = tb.constants(T)["nu0"]
    real = tb.base_integral(T, 0.05)
    assert abs(tb.base_integral(T, 0.05, 0.8 * nu0) / real - 1) < 1e-4
    assert abs(tb.base_integral(T, 0.05, -0.8 * nu0) / real - 1) > 0.1
    with pytest.raises(ValueError):
        tb.base_integral(T, 0.0)
    with pytest.raises(ValueError):
        tb.constants(1.2)
    with pytest.raises(ValueError):
        tb.required_slope(T, np.array([0.2, T]), np.zeros((2, 2)), 0.1)
