"""Lemma H2' of GATE_6_GLOBAL: a proved lower bound for c_out."""
import numpy as np
import pytest

from geocusp import certificate_iv as ci
from geocusp import feynman_contour as fc

ANGLES = {"0.6": 1.823477, "1.7": 1.308541, "4": 0.927295, "default": 1.1}


def _fields(C, x, e):
    """Inner and outer field at (x, e) in R^{1,3} x R, the invariants, and the distance from the centre."""
    X = np.array([fc.mdot(x - xi, x - xi) - e * e for xi in C.x])
    inner = np.zeros(5)
    for j in range(4):
        m = fc.smoothstep(abs(X[(j + 2) % 4]) / C.delta0 - 1.0)
        inner[:4] += m * C.frame_field(j, x)
        inner[4] += m * C.nu * e
    r = x - C.centre
    slope = r[0] / np.hypot(np.linalg.norm(r[1:]), e)
    up, down = fc.smoothstep((slope - 0.25) / 0.25), fc.smoothstep((-slope - 0.25) / 0.25)
    outer = np.append(-C.kappa_far * (up * (x - C.c_past) + down * (x - C.c_future)), -C.kappa_far * (up + down) * e)
    return X, inner, outer, np.hypot(np.linalg.norm(r), e)


def _smallest(C, n, seed, extra, lo, hi):
    """Smallest -V.n/|V| over sampled points near the cones, for the blended, the inner and the outer field."""
    rng, omega = np.random.default_rng(seed), fc.certificate(C)["omega"]
    best, count = {"field": np.inf, "inner": np.inf, "outer": np.inf}, 0
    while count < n:
        i, v = rng.integers(4), rng.normal(size=4)
        v[3] *= extra
        v /= np.linalg.norm(v)
        s = lo * (hi / lo) ** rng.uniform() / np.sqrt(2)
        t2 = s * s + rng.uniform(-1, 1) * rng.integers(2) * C.delta0
        if t2 <= 0:
            continue
        step = np.append(rng.choice([-1, 1]) * np.sqrt(t2), s * v)
        X, inner, outer, r = _fields(C, C.x[i] + step[:4], step[4])
        if not lo <= r <= hi or abs(X[i]) > (C.delta0 if r <= 2 * C.radius else omega * r):
            continue
        count += 1
        g = fc.smoothstep(r / C.radius - 1.0)
        for name, V, used in (("field", (1 - g) * inner + g * outer, True), ("inner", inner, r <= 2 * C.radius),
                              ("outer", outer, r >= C.radius)):
            size = np.linalg.norm(V)
            if used and size > 0:
                best[name] = min(best[name], (V[1:] @ step[1:] - V[0] * step[0]) / size)
    return best


@pytest.mark.parametrize("name", list(ANGLES))
def test_bound_is_positive_sufficient_and_below_the_samples(name):
    C = fc.Contour(angle=ANGLES[name])
    bound = fc.outer_margin(C)
    assert fc.certificate(C)["all"]
    # Lemma H2 needs (h0/w)(v_max + 2 h0 |p1|), and twice that for its sharper form
    assert bound["c_out"] > 1e6 * 2 * (1e-6 / 0.05) * (1e-6 + 2e-6 * np.linalg.norm(C.p[0]))
    for extra in (0, 1):
        found = _smallest(C, 4000, 7 + extra, extra, C.radius, 400.0)
        assert found["field"] >= bound["c_out"]
        assert found["inner"] >= bound["inner"]
        assert found["outer"] >= bound["far"]


def test_bound_needs_the_distance_from_the_square():
    C = fc.Contour()
    assert _smallest(C, 4000, 11, 0, 0.05, 1.2)["field"] < fc.outer_margin(C)["c_out"]


@pytest.mark.parametrize("name", ["mp", "arb"])
def test_bound_in_interval_arithmetic(name):
    pytest.importorskip("flint")
    from geocusp.arb_interval import engine

    with engine(name):
        for angle in ANGLES.values():
            for a in (angle, np.pi - angle):
                low = ci.outer_margin("--", a - 1e-6, a + 1e-6)
                assert 3e-3 < low <= fc.outer_margin(fc.tuned_contour("--", a))["c_out"]
        assert ci.outer_margin("--", 0.3, 0.312) > 4e-4
