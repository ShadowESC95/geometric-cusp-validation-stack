"""From the contour to the keyhole chain as a homology (GATE_6_GLOBAL section 7, Proposition H)."""
import numpy as np
import pytest

from geocusp import contour_homology as ch
from geocusp import cusp_local as cl
from geocusp import feynman_contour as fc


def test_null_field_and_straight_homotopy_on_the_cones():
    """Spacelike diagonals: on random points of the four cones, out to the far zone, the null field
    W = h p1 exists (the zeros needing opposite signs are never interleaved), is strictly admissible
    (h a_i < 0), and along U_t = (1 - t) sigma V + t W the imaginary part at the zero of the real part
    stays negative, the zero moving by far less than half the gap."""
    out = ch.survey(fc.Contour(region="--"), n=40, seed=1)
    assert out["inconsistent"] == 0 and out["points"] == 160
    assert out["min_admissibility"] > 0 and out["min_margin"] > 0
    assert out["max_shift_over_half_gap"] < 1e-3


def test_homotopy_near_the_edges():
    """Within 1e-3 of an edge the margin is small only at t = 0, the contour itself; for t >= 0.1 it is
    at least about t, since Im <= t h a_i there."""
    C = fc.Contour(region="--")
    rng = np.random.default_rng(4)
    count = 0
    for _ in range(80):
        j = rng.integers(4)
        base = C.x[j] + rng.uniform(0.05, 0.95) * (C.x[(j + 1) % 4] - C.x[j])
        x0 = base + 10 ** rng.uniform(-5, -3) * rng.normal(size=4)
        X, a, s, need = ch.line_zeros(C, x0)
        for i in range(4):
            if np.isfinite(s[i]) and abs(s[i]) < 0.1:
                m = ch.homotopy_margin(C, x0 + s[i] * C.p[0], i, ts=np.linspace(0.1, 1.0, 10))
                assert m["consistent"] and m["margin"] > 0.09 and m["shift_over_half_gap"] < 1e-3
                count += 1
    assert count > 50


@pytest.mark.parametrize("beta, rho, kappa", [(0.3, 0.2, 0.1), (0.7, 0.05, -0.15), (-0.5, 0.3, 0.2), (1.4, 0.2, 0.1)])
def test_alpha_only_slice_is_the_keyhole(beta, rho, kappa):
    """Step 3: at fixed (beta, rho, kappa) the alpha-only contour gives the limit of the real line with
    -i eps, which is the sum of keyholes (zero outside -T < beta < 1)."""
    f = lambda L: np.exp(0.2 * L)
    A = ch.alpha_only_slice(f, beta, rho, kappa)
    k1, k2 = (cl.general_keyhole_sum(f, beta, rho, kappa, -1.0, -1.7, e)[0] for e in (1e-7, 2e-7))
    key = 2 * k1 - k2                                  # linear in eps: extrapolated to eps = 0
    assert abs(A - key) < 1e-6 * max(abs(key), 1.0)
    assert abs(A.real) < 1e-9 * max(abs(A), 1.0)


@pytest.mark.parametrize("beta", [0.1, 0.3, 0.6, 0.9])
def test_timelike_pinch_on_rho_equal_beta_one_minus_beta(beta):
    """With s = 1, t = -0.45 the zeros of x01^2 and x03^2 need opposite signs of h and coincide exactly on
    rho = beta (1 - beta), for beta below and above T: no null field is admissible there. Off the
    surface their distance grows linearly in rho - beta (1 - beta)."""
    rho = beta * (1 - beta)
    zeros, coeff, const = cl.general_alpha_zeros(beta, rho, 0.1, 1.0, -0.45, 0.0)
    assert np.sign(coeff["u1"]) != np.sign(coeff["u3"])
    assert abs(zeros["u1"] - zeros["u3"]) < 1e-12
    gaps = [abs(cl.general_alpha_zeros(beta, rho + d, 0.1, 1.0, -0.45, 0.0)[0]["u1"]
                - cl.general_alpha_zeros(beta, rho + d, 0.1, 1.0, -0.45, 0.0)[0]["u3"]) for d in (1e-3, 2e-3)]
    assert abs(gaps[1] / gaps[0] - 2) < 1e-9


def test_null_field_vanishes_linearly_at_the_closing_edges_and_jumps_on_L12():
    """At the zeros of the cone of x_3 near the edges (2,3) and (3,4), |h a_3| tends to 0 linearly with the
    gap (the field vanishes where the zeros pinch); next to the edge (1,2), where a_1 = a_2 = 0, h tends
    to +h0 and -h0 from the two sides of beta = 0, so W is discontinuous on L12."""
    C = fc.Contour(region="--")
    p1 = C.p[0]
    for j in (1, 2):                                    # the edges (2,3) and (3,4): x[j] to x[j+1]
        base = C.x[j] + 0.4 * (C.x[j + 1] - C.x[j])
        e = np.array([0.0, 0.3, -0.5, 0.8])
        vals = []
        for d in (1e-3, 1e-4):
            x0 = base + d * e
            X, a, s, need = ch.line_zeros(C, x0)
            i = 2                                        # the cone of x_3
            x = x0 + s[i] * p1
            h, gap, ok = ch.null_field(C, x, h0=1e-6, width=0.05)
            assert ok and h * a[i] < 0
            vals.append((abs(h), gap))
        assert vals[1][0] < 0.2 * vals[0][0] and vals[1][1] < 0.2 * vals[0][1]
    from geocusp import lorentzian_edges as le

    pm, pp = C.p[0], C.p[1]                              # near the interior of (1,2), beta = +-1e-6
    e1, e2 = le._transverse_basis(pm, pp)
    mid = C.x[0] + 0.5 * pm
    side = []
    for sgn in (1, -1):
        x = mid + sgn * 1e-6 * pp + 1e-4 * e1
        side.append(ch.null_field(C, x, h0=1e-6, width=0.05)[0])
    assert side[0] * side[1] < 0 and min(abs(side[0]), abs(side[1])) > 1e-7


def test_end_chain_lies_on_the_cone_along_L3():
    """x_3 + C p1 is inside the cone of x_3: at t = 1 the null field leaves points of L3 on that cone, which
    is why Proposition H needs tubes around L12, L3, L4."""
    C = fc.Contour(region="--")
    p1 = C.p[0]
    for lam in (0.7, -2.0, 3.1):
        x = C.x[2] + lam * p1
        h = ch.null_field(C, x)[0]
        z = x + 1j * h * p1 - C.x[2]
        assert abs(fc.mdot(z, z)) < 1e-15
