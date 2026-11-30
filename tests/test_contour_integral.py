"""A direct numerical integral over the contour (geocusp.contour_integral)."""
from math import pi

import numpy as np
import pytest

from geocusp import contour_integral as ci
from geocusp import feynman_contour as fc

EXTENDED = np.finfo(np.longdouble).eps < 1e-18


@pytest.fixture(scope="module")
def reduced():
    return ci.ReducedContour(fc.Contour(region="--"))


def generic_lines(n=12, seed=0):
    rng = np.random.default_rng(seed)
    return np.column_stack([rng.uniform(-2.5, 1.5, n), rng.uniform(-1.5, 2.5, n), 10 ** rng.uniform(-1.5, 0.3, n)])


@pytest.mark.parametrize("region", ["--", "+-", "-+"])
def test_reduced_field_is_the_field_in_extra_dimensions(region):
    """In (t, x, z, rho), rho^2 = y^2 + e^2: the same displacement as `field_extended` at (t, x, y, z; e)."""
    C = fc.Contour(region=region)
    R = ci.ReducedContour(C)
    rng = np.random.default_rng(0)
    for trial in range(300):
        scale = C.radius * 10 ** rng.uniform(-2, 0.7)
        x0 = C.centre + rng.normal(size=4) * scale
        e = 0.0 if trial % 5 == 0 else rng.normal() * scale * 10 ** rng.uniform(-2, 0)
        v4, ve = fc.field_extended(C, x0, np.array([e]))
        V, sigma = R.field(np.array([[x0[0], x0[1], x0[3], np.hypot(x0[2], e)]]))
        size = max(np.linalg.norm(v4), 1e-300)
        assert np.abs(V[0] - v4[[0, 1, 3]]).max() < 1e-12 * size
        assert abs(sigma[0] * x0[2] - v4[2]) < 1e-12 * size and abs(sigma[0] * e - ve[0]) < 1e-12 * size


def test_jacobian_reduces_with_y_among_the_extra_coordinates(reduced):
    """det_5 in (t, x, y, z, e) equals (1 + i sigma) det_4 in (t, x, z, rho): Appendix A.9 with one more
    coordinate counted as extra."""
    C = fc.Contour(region="--")
    rng = np.random.default_rng(1)
    h = 1e-6

    def image5(point):
        v4, ve = fc.field_extended(C, point[:4], point[4:])
        return np.concatenate([point[:4] + 1j * v4, point[4:] + 1j * ve])

    for _ in range(60):
        scale = C.radius * 10 ** rng.uniform(-1.5, 0.6)
        point = np.concatenate([C.centre + rng.normal(size=4) * scale, [rng.normal() * scale]])
        base = image5(point)
        M5 = np.column_stack([(image5(point + h * np.eye(5)[b]) - base) / h for b in range(5)])
        P = np.array([[point[0], point[1], point[3], np.hypot(point[2], point[4])]])
        Z, sigma = reduced.image(P)
        M4 = np.empty((1, 4, 4), dtype=complex)
        for b in range(4):
            shifted = P.copy()
            shifted[0, b] += h
            M4[0, :, b] = (reduced.image(shifted)[0][0] - Z[0]) / h
        assert abs(np.linalg.det(M5) - (1 + 1j * sigma[0]) * ci._det4(M4)[0]) < 1e-7
        assert abs(ci._det4(M4)[0] - np.linalg.det(M4[0])) < 1e-12


def test_jacobian_by_automatic_differentiation(reduced):
    """The forward differences used for det_4 against exact derivatives from jax, in all zones and in
    the shells where the cutoffs switch (where the derivatives of V are largest)."""
    pytest.importorskip("jax")
    rng = np.random.default_rng(2)
    scale = reduced.radius * 10 ** rng.uniform(-1.5, 0.6, 400)
    P = np.column_stack([reduced.centre + rng.normal(size=(400, 3)) * scale[:, None], np.abs(rng.normal(size=400)) * scale])
    exact = ci.jacobian_autodiff(reduced, P)
    Z, _ = reduced.image(P)
    M = np.empty((len(P), 4, 4), dtype=complex)
    for b in range(4):
        shifted = P.copy()
        shifted[:, b] += 1e-6
        M[:, :, b] = (reduced.image(shifted)[0] - Z) / 1e-6
    differences = ci._det4(M)
    assert np.max(np.abs(differences - exact)) < 2e-7       # observed 3e-8: the step of the differences
    assert np.max(np.abs(exact - 1)) > 1e-3            # the Jacobian is not trivially one


def test_time_integral_converges_and_follows_the_residue_formula(reduced):
    """Halving the step changes the integral along a line by less than 2e-3. On most lines it is
    within 1e-3 of the residue formula for the real line with -i0. It is not equal to it: the
    difference is of the order of the derivatives of V times the single residues, which can be a
    thousand times their sum (third line below: two poles on the same side 0.006 apart, where the
    integral has a part of 34 per cent that the residue formula lacks, stable under refinement).
    Only the integral over all lines is the same. Without the Jacobian even that fails."""
    Q = generic_lines()
    coarse = reduced.line_integral(Q, 0.3)
    fine = reduced.line_integral(Q, 0.3, step=0.05)
    assert np.max(np.abs(coarse - fine) / np.abs(fine)) < 2e-3
    limit = reduced.residue_limit(Q)
    relative = np.abs(fine - limit) / np.abs(limit)
    assert np.median(relative) < 1e-3 and np.sum(relative < 1e-2) >= 11
    assert np.max(np.abs(fine.imag - limit.imag) / np.abs(limit)) < 1e-2
    assert np.all(fine.imag < 0)                                         # -i times a positive number
    assert 0.2 < relative[2] < 0.5
    bare = reduced.line_integral(Q, 0.3, step=0.05, jacobian=False)
    assert np.abs(bare[2] - limit[2]) / np.abs(limit[2]) > 2


@pytest.mark.skipif(not EXTENDED, reason="numpy longdouble is not an extended type on this platform")
def test_collinear_growth_next_to_an_edge(reduced):
    """At distance r from an edge the time integral is -i c / r^2: the collinear singularity, integrable
    only because eta > 0. Extended precision gives the same c from r = 1e-2 to 1e-6; float64 has lost
    it by r = 1e-5, where the poles are closer to the real line than the spacing of the numbers."""
    sampler = ci.Sampler(reduced, 0.3)

    def line(r):
        xz = sampler.A[0] + 0.37 * sampler.e[0] + r * np.cos(1.0) * sampler.n[0]
        return np.array([[xz[0], xz[1], r * np.sin(1.0)]])

    scaled = {}
    for r in (1e-2, 1e-3, 1e-4, 1e-5, 1e-6):
        value = reduced.line_integral(line(r).astype(np.longdouble), 0.3, U=26.0, low=-55.0).astype(complex)[0]
        scaled[r] = -value.imag * r * r
        assert abs(value.real) < 2e-3 * abs(value.imag)
    assert abs(scaled[1e-2] / scaled[1e-3] - 1) < 0.05
    for r in (1e-4, 1e-5, 1e-6):
        assert abs(scaled[r] / scaled[1e-3] - 1) < 5e-3
    # the constant: the two zeros that pinch give -i pi / (L rho_perp^2 X_3 X_4), L the length of the
    # edge and X_3, X_4 the other two invariants at the foot of the perpendicular
    foot = reduced.x[0] + 0.37 * reduced.p[0]
    others = [ci._mdot3(foot - reduced.x[k], foot - reduced.x[k]) for k in (2, 3)]
    assert abs(scaled[1e-4] / (pi / (sampler.L[0] * others[0] * others[1])) - 1) < 2e-3
    # closer than 80 bits resolve: 40 digits with the contour of contour_mp, whose edges are exactly null
    deep = ci.line_integral_mp(fc.Contour(region="--"), line(1e-7)[0], 0.3)
    assert abs(-deep.imag * 1e-14 / (pi / (sampler.L[0] * others[0] * others[1])) - 1) < 1e-5
    assert abs(deep.real) < 1e-5 * abs(deep.imag)
    lost = reduced.line_integral(line(1e-7).astype(np.longdouble), 0.3, U=26.0, low=-55.0).astype(complex)[0]
    assert abs(-lost.imag * 1e-14 / scaled[1e-3] - 1) > 0.1
    double = reduced.line_integral(line(1e-5), 0.3)[0]
    assert abs(-double.imag * 1e-10 / scaled[1e-3] - 1) > 0.1
    good = reduced.line_integral(line(1e-3), 0.3)[0]
    assert abs(-good.imag * 1e-6 / scaled[1e-3] - 1) < 2e-3


def test_sampling_densities_integrate_a_known_function(reduced):
    """The importance weights are exact for the points drawn: Gaussians over the half space rho > 0,
    centred in the middle, on an edge and next to a cusp, are recovered from the same samples."""
    from math import erf

    for eta in (0.3, 0.45):
        sampler = ci.Sampler(reduced, eta)
        middle = np.append(sampler.c0, 0.0)
        on_edge = np.append(sampler.A[1] + 0.5 * sampler.e[1], 0.0)
        at_cusp = np.append(sampler.A[2] + 0.01 * sampler.n[2], 0.02)
        for centre, width, tolerance in ((middle, 1.0, 0.005), (on_edge, 0.2, 0.02), (at_cusp, 0.1, 0.04)):
            total = 0.0
            for channel in range(5):
                Q = sampler.draw(channel, 2 ** 15, np.random.default_rng([7, channel]))
                g = np.exp(-np.sum((Q - centre) ** 2, axis=1) / width ** 2)
                total += sampler.w[channel] * np.mean(g / sampler.q_total(Q))
            exact = pi ** 1.5 / 2 * width ** 3 * (1 + erf(centre[2] / width))
            assert abs(total / exact - 1) < tolerance


def test_direct_integral_over_the_contour_agrees_with_the_proof():
    """eta^2 s t I_eta[1] from 2560 lines of the contour itself against the Mellin-Barnes value
    (2.850891 at eta = 0.45). A run with 204 800 lines gave 2.84891 +- 0.00152."""
    out = ci.direct_integral(eta=0.45, lines_per_channel=128, replicates=4, seed=1)
    assert out["lines"] == 2560 and abs(out["exact"][0] - 2.850891) < 1e-6
    assert out["error"] < 0.12
    assert out["difference_in_errors"] < 4 and out["relative_difference"] < 0.06
    assert abs(out["value"][1]) < 0.01


def test_paired_comparison_resolves_the_jacobian():
    """The same lines three ways, differences only. With the displacement a thousand times the
    default, the integral over the contour still equals the residue sum within the error, and
    leaving out the Jacobian changes it by about five per cent. (At the default constants the same
    comparison on 12 800 lines gives 4e-6 and 1.7e-4 with an error of 3e-5.)"""
    out = ci.paired_comparison(eta=0.45, lines_per_channel=64, replicates=4, seed=2, scale=1000.0)
    assert out["lines"] == 1280 and not out["certificate"]
    same, bare = out["contour_minus_residue_sum"], out["without_jacobian_minus_residue_sum"]
    assert same["in_errors"] < 3 and abs(complex(*same["relative"])) < 0.01
    assert bare["relative"][0] < -0.02 and bare["in_errors"] > 2.5
    for bad in (dict(eta=0.7), dict(replicates=1), dict(scale=0.0), dict(contour=fc.Contour(region="-+"))):
        with pytest.raises(ValueError):
            ci.paired_comparison(**bad)


def test_weights_polynomial_in_log_z(reduced):
    """log z on the contour is the derivative of z^p at p = 0, and the proved value of a polynomial
    in log z is the same combination of derivatives of the Mellin-Barnes function."""
    rng = np.random.default_rng(4)
    P = np.column_stack([rng.normal(size=(8, 3)), np.abs(rng.normal(size=8))])
    plain = reduced.integrand(P, 0.45)
    assert np.max(np.abs(reduced.integrand(P, 0.45, logs=(1.0,)) - plain) / np.abs(plain)) < 1e-14
    derivative = (reduced.integrand(P, 0.45, power=1e-6) - reduced.integrand(P, 0.45, power=-1e-6)) / 2e-6
    log_weight = reduced.integrand(P, 0.45, logs=(0.0, 1.0))
    assert np.max(np.abs(log_weight - derivative) / np.abs(log_weight)) < 1e-7
    ratio = reduced.s / reduced.t
    value = ci.exact_value(0.45, ratio)
    step = 1e-3
    second = (ci.exact_value(0.45, ratio, step) - 2 * value + ci.exact_value(0.45, ratio, -step)) / step ** 2
    benchmark = ci.exact_value(0.45, ratio, logs=(pi ** 2, 0.0, 1.0))        # log^2 z + pi^2
    assert abs(benchmark - (second + pi ** 2 * value)) < 1e-4
    assert abs(benchmark.real - 21.147209) < 1e-5 and abs(benchmark.imag) < 1e-9


def test_direct_integral_argument_checks():
    for bad in (dict(eta=0.6), dict(eta=0.3, power=0.35), dict(replicates=1), dict(lines_per_channel=0),
                dict(contour=fc.Contour(region="+-")), dict(power=0.1, logs=(1.0, 2.0)), dict(logs=())):
        with pytest.raises(ValueError):
            ci.direct_integral(**bad)
