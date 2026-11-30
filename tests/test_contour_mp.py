"""The contour in arbitrary precision (geocusp.contour_mp), where float64 fails."""
import random

import mpmath as mp
import numpy as np
import pytest

from geocusp import contour_mp as cm
from geocusp import feynman_contour as fc
from geocusp import phase_bound as pb

E_Y = [mp.mpf(0), mp.mpf(0), mp.mpf(1), mp.mpf(0)]       # transverse to every edge of the family


@pytest.fixture
def digits():
    old = mp.mp.dps

    def set_digits(n):
        mp.mp.dps = n

    yield set_digits
    mp.mp.dps = old


def transverse(M, j):
    """The second unit vector orthogonal to both edges at the cusp x_j (the first is E_Y)."""
    a, b = M.p[(j - 1) % 4], M.p[j]
    w = [a[1] * b[3] - a[3] * b[1], a[0] * b[3] - a[3] * b[0], mp.mpf(0), a[1] * b[0] - a[0] * b[1]]
    return [c / mp.sqrt(-cm.mdot(w, w)) for c in w]


def frame_point(M, j, alpha, beta, rho, theta=0):
    """x_j + alpha p_{j-1} + beta p_j + a transverse vector of length sqrt(rho) at angle theta."""
    pm, pp, w = M.p[(j - 1) % 4], M.p[j], transverse(M, j)
    return [M.x[j][a] + alpha * pm[a] + beta * pp[a]
            + mp.sqrt(rho) * (mp.cos(theta) * E_Y[a] + mp.sin(theta) * w[a]) for a in range(4)]


TWO_PI = 6.283185307179586


@pytest.mark.parametrize("make", [lambda: fc.Contour(region="--"), lambda: fc.Contour(region="+-"),
                                  lambda: fc.tuned_contour("-+", 2.6)])
def test_agrees_with_the_float_field_at_generic_points(make, digits):
    """Field and displaced invariants in four dimensions and with one or two extra coordinates."""
    digits(40)
    C = make()
    M = cm.ContourMP.from_contour(C)
    rng = np.random.default_rng(3)
    for trial in range(90):
        scale = C.radius * 10 ** rng.uniform(-1.5, 0.7)          # inner, blend and outer zones
        x0 = C.centre + rng.normal(size=4) * scale
        k = trial % 3
        e = rng.normal(size=k) * scale * 10 ** rng.uniform(-2, 0) if k else np.zeros(0)
        if k:
            v4, ve = fc.field_extended(C, x0, e)
            X, _ = fc.displaced_extended(C, x0, e)
        else:
            v4, ve = C.field(x0), np.zeros(0)
            X, _ = C.displaced_invariants(x0)
        Xm, (m4, me) = M.displaced([mp.mpf(float(c)) for c in x0], [mp.mpf(float(c)) for c in e])
        size = max(np.linalg.norm(np.concatenate([v4, ve])), 1e-300)
        assert max(abs(float(a) - b) for a, b in zip(m4 + me, list(v4) + list(ve))) < 1e-12 * size
        assert max(abs(complex(a) - b) / abs(b) for a, b in zip(Xm, X)) < 1e-12


def test_the_phase_can_exceed_two_pi_for_admissible_constants(digits):
    """GATE_6_PHASE section 6: with delta0, kappa, nu of the default contour multiplied by 0.4 every
    condition holds, and at this real point arg z = 2 pi + 5.9 nu. Here at 50 digits."""
    digits(50)
    C = fc.Contour(region="+-", delta0=0.01, kappa=8e-9, nu=6e-8)
    assert fc.certificate(C)["all"] and pb.phase_bound(C)["all_conditions"]
    M = cm.ContourMP.from_contour(C)
    x0 = [mp.mpf(s) for s in ("0.04233112", "-0.09263057", "-6.5e-7", "0.05679225")]
    X, _ = M.displaced(x0)
    excess = M.arg_z(X) - 2 * mp.pi
    assert abs(excess - mp.mpf("3.5371884e-7")) < mp.mpf("1e-13")
    assert abs(excess / M.nu - mp.mpf("5.8953")) < mp.mpf("1e-3")
    assert excess < pb.phase_bound(C)["bound_inner"]


def test_sharp_bound_next_to_a_cusp_where_float64_loses_the_phase(digits):
    """Proposition R5' of GATE_6_PHASE: where the three invariants of a cusp with a timelike
    diagonal are within delta0 of zero, K_c <= 2 nu/(1 - nu^2) + 4 kappa^2/(1 - 4 kappa^2).
    Beyond the cusp (alpha > 0, beta < 0), at offsets down to 1e-25 and in every transverse
    direction, the largest K_c in 50-digit arithmetic is 2 nu to eleven digits, which is the
    bound up to its kappa^2 term; in float64 the same points give K_c of order one."""
    digits(50)
    C = fc.Contour(region="+-")
    M = cm.ContourMP.from_contour(C)
    bound = 2 * M.nu / (1 - M.nu**2) + 4 * M.kappa**2 / (1 - 4 * M.kappa**2)
    rng = random.Random(5)
    largest, largest_float, count = mp.mpf("-inf"), -np.inf, 0
    for c in M.timelike_cusps():
        for _ in range(200):
            alpha = mp.mpf(10) ** rng.uniform(-25, -3)
            beta = -mp.mpf(10) ** rng.uniform(-25, -3)
            rho = mp.mpf(10) ** rng.uniform(-50, -6)
            x0 = frame_point(M, c, alpha, beta, rho, rng.uniform(0, TWO_PI))
            r = M.invariants(x0)
            assert max(abs(r[(c - 1) % 4]), abs(r[c]), abs(r[(c + 1) % 4])) <= M.delta0
            X, _ = M.displaced(x0)
            largest = max(largest, M.k_values(X)[c])
            largest_float = max(largest_float, pb.k_values(C, [float(v) for v in x0])["K"][c])
            count += 1
    assert count == 400
    assert largest <= bound and largest > bound * (1 - mp.mpf("1e-8"))
    assert abs(largest / (2 * M.nu) - 1) < mp.mpf("1e-11")
    assert largest_float > 1.0                       # float64 cannot resolve these points


def test_a_nearly_degenerate_square_far_beyond_float64(digits):
    """The scaled family of GATE_6_PHASE section 7.1 at distance 1e-9 from the degenerate
    square, region (+,-): |D'| = 1e-18, delta0 = 5e-20, kappa = nu = 4e-44. Near every cone
    sampled the imaginary part is not positive, and the phase stays below the proved bound (in
    fact below 2 pi in this region). A sample, in both transverse directions; not a cover."""
    digits(90)
    M = cm.ContourMP.scaled_family("+-", mp.mpf("1e-9"))
    assert abs(min(abs(D) for D in M.D) - mp.mpf("1e-18")) < mp.mpf("1e-30")
    assert abs(max(abs(D) for D in M.D) - 4) < mp.mpf("1e-17")
    rng = random.Random(7)
    near, largest_im, largest_phase = 0, mp.mpf("-inf"), mp.mpf("-inf")
    for trial in range(450):
        j = trial % 4
        kind = trial % 3
        sign = lambda: rng.choice((-1, 1))
        if kind == 0:                                 # around the cusp, from far below delta0 upwards
            alpha, beta = sign() * mp.mpf(10) ** rng.uniform(-40, 1), sign() * mp.mpf(10) ** rng.uniform(-40, 1)
            rho = mp.mpf(10) ** rng.uniform(-60, 0)
        elif kind == 1:                               # next to the cone of the cusp
            alpha, beta = sign() * mp.mpf(10) ** rng.uniform(-25, 0), sign() * mp.mpf(10) ** rng.uniform(-25, 0)
            rho = alpha * beta * M.D[j]
            if rho <= 0:
                continue
            rho *= 1 + sign() * mp.mpf(10) ** rng.uniform(-30, -1)
        else:                                         # along an edge
            alpha, beta = sign() * mp.mpf(10) ** rng.uniform(-40, -19), mp.mpf(rng.uniform(0, 1))
            rho = mp.mpf(10) ** rng.uniform(-70, -19)
        x0 = frame_point(M, j, alpha, beta, rho, rng.uniform(0, TWO_PI))
        real = M.invariants(x0)
        X, _ = M.displaced(x0)
        for i in range(4):
            if abs(real[i]) <= M.delta0:
                near += 1
                largest_im = max(largest_im, mp.im(X[i]))
        assert min(abs(v) for v in X) > 0
        largest_phase = max(largest_phase, abs(M.arg_z(X)) - 2 * mp.pi)
    assert near > 500 and largest_im <= 0
    assert largest_phase < mp.mpf("0.18826")          # the certified bound for d <= 0.1
    assert largest_phase < 0                          # and here the phase does not reach 2 pi


def test_spacelike_region_near_a_degenerate_square_with_extra_coordinates(digits):
    """The same family in the region (-,-), at both degenerate ends, with one or two extra
    coordinates on half of the points. Here the phase does exceed 2 pi, by far less than the
    proved 2 pi + 4e; near every cone sampled the imaginary part is not positive."""
    digits(90)
    for end in ("pi", "0"):
        M = cm.ContourMP.scaled_family("--", mp.mpf("1e-9"), end)
        rng = random.Random(11)
        near, largest_im, largest_phase = 0, mp.mpf("-inf"), mp.mpf("-inf")
        for trial in range(240):
            j = trial % 4
            sign = lambda: rng.choice((-1, 1))
            alpha, beta = sign() * mp.mpf(10) ** rng.uniform(-30, 1), sign() * mp.mpf(10) ** rng.uniform(-30, 1)
            rho = mp.mpf(10) ** rng.uniform(-50, 0)
            x0 = frame_point(M, j, alpha, beta, rho, rng.uniform(0, TWO_PI))
            k = (trial // 4) % 3
            e = [mp.mpf(10) ** rng.uniform(-30, -5) * sign() for _ in range(k)]
            real = M.invariants(x0, e)
            X, _ = M.displaced(x0, e)
            for i in range(4):
                if abs(real[i]) <= M.delta0:
                    near += 1
                    largest_im = max(largest_im, mp.im(X[i]))
            assert min(abs(v) for v in X) > 0
            largest_phase = max(largest_phase, abs(M.arg_z(X)) - 2 * mp.pi)
        assert near > 150 and largest_im <= 0
        assert largest_phase < mp.mpf("0.2326")       # 4e, the proved excess in this region


def test_rescaled_contour_and_argument_checks(digits):
    digits(40)
    C = fc.tuned_contour("+-", 0.9, scale=2.0)
    M = cm.ContourMP.from_contour(C)
    rng = np.random.default_rng(1)
    for _ in range(30):
        x0 = C.centre + rng.normal(size=4) * C.radius * 10 ** rng.uniform(-1.5, 0.5)
        Xm, (m4, _) = M.displaced([mp.mpf(float(c)) for c in x0])
        X, v = C.displaced_invariants(x0)
        assert max(abs(float(a) - b) for a, b in zip(m4, v)) < 1e-11 * max(np.linalg.norm(v), 1e-300)
        assert max(abs(complex(a) - b) / abs(b) for a, b in zip(Xm, X)) < 1e-11
    C.p = C.p * 1.5                                   # edges that are no longer those of the square
    with pytest.raises(ValueError):
        cm.ContourMP.from_contour(C)
    assert M.cutoffs(M.centre) == (0, 0)              # the centre itself: both far fields off
    up = [M.centre[0] + 1] + M.centre[1:]
    assert M.cutoffs(up) == (1, 0)
    for bad in (0, -1, 2):
        with pytest.raises(ValueError):
            cm.ContourMP.scaled_family("+-", bad)
    with pytest.raises(ValueError):
        cm.ContourMP.scaled_family("+-", 0.01, "0")   # that end exists only in the region (-,-)
