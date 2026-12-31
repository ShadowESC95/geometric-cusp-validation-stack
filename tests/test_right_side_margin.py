"""GATE_6_GLOBAL Lemma H2'': the right side of the margin next to the closing edges and their lines."""
import random

import mpmath as mp
import pytest

from geocusp.contour_mp import ContourMP, cusp_ball_data, displaced_invariant


@pytest.fixture
def contour():
    old, mp.mp.dps = mp.mp.dps, 100
    yield ContourMP()
    mp.mp.dps = old


def ratio(contour, j, d, h0="1e-6"):
    """The largest (h0/w) K/b on the cone of x_j beyond the cusp, at distance d, on the right side."""
    best = mp.mpf(0)
    for k in range(-12, 13, 2):
        rho = d**3 * mp.mpf(10) ** (mp.mpf(k) / 4)
        other = rho / (d * contour.D[j])                    # x0j^2 = alpha beta D - rho = 0
        for alpha, beta in ((d, other), (-other, -d)):
            for m in range(4):
                q = cusp_ball_data(contour, j, j, alpha, beta, rho, mp.pi * m / 2, h0, v_max=h0)
                assert abs(q["X"]) < mp.mpf(10) ** -60 * rho and q["b"] > 0
                if q["h"] * q["a"] <= 0:
                    best = max(best, mp.mpf(h0) / mp.mpf("0.05") * q["K"] / q["b"])
    return best


@pytest.mark.parametrize("j", [2, 3])
def test_the_factor_two_margin_fails_beyond_x3_and_x4_for_every_h0(contour, j):
    """An earlier version claimed (h0/w) K <= b/2 there. A smaller h0 only moves the failure."""
    assert ratio(contour, j, mp.mpf("1e-10")) < 0.5
    assert ratio(contour, j, mp.mpf("1e-24")) > 1e3
    assert ratio(contour, j, mp.mpf("1e-24"), "1e-8") < 2 < 1e3 < ratio(contour, j, mp.mpf("1e-32"), "1e-8")
    growth = (ratio(contour, j, mp.mpf("1e-30")) / ratio(contour, j, mp.mpf("1e-20"))) ** (mp.mpf(1) / 10)
    assert abs(growth / mp.sqrt(10) - 1) < 0.05


def test_the_replacement_bounds_hold_where_it_fails(contour):
    rng, large, seen = random.Random(3), 0, 0
    grid = [mp.mpf(0), mp.mpf(1)] + [mp.mpf(10) ** -k for k in range(1, 28, 3)] + [mp.mpf(k) / 6 for k in range(1, 6)]
    while seen < 250:
        j, d = rng.choice((0, 1, 2, 3)), mp.mpf(10) ** rng.uniform(-30, -3)
        closing = {0: (0,), 1: (1,), 2: (0, 1), 3: (0, 1)}[j]     # alpha along p_{j-1}, beta along p_j, not along p_1
        val, rho = d * rng.choice((1, -1)), d**2 * mp.mpf(10) ** rng.uniform(-32, -2)
        other = rho / (val * contour.D[j])
        alpha, beta = (val, other) if rng.choice(closing) == 0 else (other, val)
        q = cusp_ball_data(contour, j, j, alpha, beta, rho, mp.mpf(rng.uniform(0, 6.3)))
        if q["h"] * q["a"] > 0:
            continue
        seen += 1
        large += mp.mpf("2e-5") * q["K"] > q["b"] / 2
        theta, C_a = abs(q["V2"]) / q["b"], abs(q["Vp"]) / abs(q["a"])
        assert theta < 1e-5 and C_a < 1e-5
        ends = min(abs(displaced_invariant(q, 0)), abs(displaced_invariant(q, 1)))
        for u in grid:
            value = abs(displaced_invariant(q, u))
            assert value >= ends / (2 + theta + 2 * C_a)
            assert value >= max(abs(q["X"]), 2 * u * q["b"]) / (1 + theta / 2 + 2 * C_a)
    assert large > 5


def test_the_sign_is_needed(contour):
    """Control: with only the sign of h reversed, X can be chosen so that the displaced invariant vanishes."""
    d = mp.mpf("1e-12")
    rho = d**3
    right = cusp_ball_data(contour, 2, 2, d, rho / (d * contour.D[2]), rho, mp.mpf(1))
    assert right["h"] * right["a"] < 0
    wrong = dict(right, h=-right["h"])
    u = wrong["h"] * wrong["a"] / (wrong["h"] * wrong["a"] + 2 * wrong["b"])
    for q, vanishes in ((wrong, True), (right, False)):
        shift = u * (u * q["V2"] + 2 * (1 - u) * q["h"] * q["Vp"])
        bound = max(abs(shift), 2 * u * q["b"])
        value = abs(displaced_invariant(dict(q, X=shift), u))
        assert (value < mp.mpf(10) ** -60 * bound) if vanishes else (value > bound / 1.01)


def test_agrees_with_the_full_field_near_a_cusp(contour):
    """The frame of x_j alone is the whole field there: X, b, V^2 and V.p1 against ContourMP.field."""
    def dot(a, b):
        return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]

    for j in range(4):
        for i in ((j - 1) % 4, j, (j + 1) % 4):
            for alpha, beta in ((-1, 2), (1, -2), (2, 1)):
                q = cusp_ball_data(contour, j, i, alpha * mp.mpf("1e-3"), beta * mp.mpf("1e-3"), mp.mpf("1e-7"),
                                   mp.mpf(1), v_max=1)
                n = [c - m for c, m in zip(q["x"], contour.x[i])]
                V = contour.field(q["x"])[0]
                for mine, full in ((q["X"], dot(n, n)), (q["b"], -dot(V, n)), (q["V2"], dot(V, V)),
                                   (q["Vp"], dot(V, contour.p[0]))):
                    assert abs(mine - full) <= mp.mpf(10) ** -80
                assert q["b"] > 0 and q["d"] < 0.0088
