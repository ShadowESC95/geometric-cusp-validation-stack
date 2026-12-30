"""The Lorentzian chain of the cusp-local model as a regularised twisted cycle (GATE_6_GLOBAL section 7)."""
from math import pi

import numpy as np
import pytest

from geocusp import twisted_cycle as tc


def test_resolution_identities_are_exact():
    """Lemma T1: in the coordinates (beta, y, x) the three invariants are monomials and the
    regulated form is a product. Checked with sympy."""
    identities = tc.resolution_identities()
    assert len(identities) == 8 and all(identities.values())


@pytest.mark.parametrize("power, eta", [(0.2, 0.3), (-0.3, 0.1), (0.2, 0.01), (0.0, 0.001)])
def test_real_chain_closed_form_and_regularisation_for_powers(power, eta):
    """Theorem T for z^p: the integral over the real chain is the closed form of CUSP_LOCAL_MODEL
    section 8, and it equals torus/(e - 1)^2 + (one circle)/(e - 1) + (no circle)."""
    d = tc.decomposition(lambda L: np.exp(power * L), eta, 0.5)
    exact = tc.closed_form_power(power, eta)
    assert abs(d["real_chain"] - exact) < 1e-10 * abs(exact)
    assert abs(d["regularised"] - d["real_chain"]) < 1e-9 * abs(exact)
    assert abs(d["square"] - d["torus_over_factor_squared"]) < 1e-9 * abs(exact)
    assert abs(d["torus"]) > 0 and abs(d["no_circle"]) > 0


def test_regularisation_for_a_weight_that_does_not_factorise():
    """log^2 z + pi^2: the square (0, R)^2 equals the torus term for two radii, and the torus period
    at small eta is (2 pi i)^3 M[F], the period of the weighted-divisor form over the capped cycle."""
    f = lambda L: L ** 2 + pi ** 2
    mean = 2 * pi ** 2 / 3
    for eta, R in ((0.3, 0.5), (0.1, 0.3)):
        d = tc.decomposition(f, eta, R)
        assert abs(d["square"] - d["torus_over_factor_squared"]) < 1e-9 * abs(d["real_chain"])
        assert abs(d["regularised"] - d["real_chain"]) < 1e-9 * abs(d["real_chain"])
    small = tc.decomposition(f, 0.001, 0.5)
    assert abs(small["torus"] / (2j * pi) ** 3 - mean) < 0.05
    assert abs(0.001 ** 2 * small["real_chain"] / (2j * pi) - mean) < 0.01
    # the terms with one circle or none stay bounded as eta -> 0: they give at most a single pole
    coarse = tc.decomposition(f, 0.01, 0.5)
    for a, b in zip(small["one_circle"] + [small["no_circle"]], coarse["one_circle"] + [coarse["no_circle"]]):
        assert abs(a) < 1.5 * abs(b) + 1.0


def test_torus_period_does_not_depend_on_the_radius_at_eta_zero():
    """At eta -> 0 the torus integral is two residues, whatever R; at eta > 0 it depends on R, and only
    the sum of the four terms does not."""
    f = lambda L: L ** 2 + pi ** 2
    a, b = tc.decomposition(f, 1e-4, 0.3), tc.decomposition(f, 1e-4, 0.6)
    assert abs(a["torus"] - b["torus"]) < 2e-2 * abs(a["torus"])
    c, d = tc.decomposition(f, 0.3, 0.3), tc.decomposition(f, 0.3, 0.6)
    assert abs(c["torus"] - d["torus"]) > 0.1 * abs(c["torus"])
    assert abs(c["regularised"] - d["regularised"]) < 1e-9 * abs(c["regularised"])


def test_strip_width_is_needed():
    """The hypothesis of Theorem T asks for f holomorphic on |Im L| < pi + 2 asin R. With a pole at
    L = 3.9 i the identity holds for R = 0.3 (pi + 2 asin 0.3 = 3.75) and fails for R = 0.5 (4.19)."""
    f = lambda L: 1 / (L - 3.9j)
    a, b = tc.decomposition(f, 0.3, 0.3), tc.decomposition(f, 0.3, 0.5)
    assert abs(a["regularised"] - a["real_chain"]) < 1e-9 * abs(a["real_chain"])
    assert abs(b["regularised"] - b["real_chain"]) > 1e-3 * abs(b["real_chain"])


@pytest.mark.parametrize("eta, R, T", [(0.3, 0.05, 1.7), (0.1, 0.03, 0.6)])
def test_full_integrand_next_to_the_cusp(eta, R, T):
    """Proposition T': with the far propagator and the exact cross-ratio, and the transverse angle
    integrated, the regulated square still equals the torus term, although the value differs from
    the model's by about one per cent."""
    for f in (lambda L: L ** 2 + pi ** 2, lambda L: np.exp(0.2 * L)):
        out = tc.full_near_end(f, eta, R, T, n=10)
        assert out["bound"] < 1
        assert abs(out["square"] - out["torus_over_factor_squared"]) < 1e-10 * abs(out["square"])
        assert 1e-4 < abs(out["square"] - out["model_square"]) / abs(out["square"]) < 0.05
    with pytest.raises(ValueError):
        tc.full_near_end(lambda L: L, eta, 0.4, T)          # the far propagator can vanish


def test_far_propagator_in_the_resolved_coordinates():
    """The ratio r = x04^2/t used in Proposition T' against the invariants of `cusp_local`, at complex
    points, and the full cross-ratio as r times that of the model."""
    from geocusp import cusp_local as cl

    T = 1.7
    rng = np.random.default_rng(5)
    for _ in range(50):
        beta, y = [0.3 * rng.uniform(0.1, 1) * np.exp(2j * pi * rng.uniform()) for _ in range(2)]
        x, theta = -np.exp(-1j * rng.uniform(-3, 3)), rng.uniform(0, pi)
        alpha, rho = y * (x + beta * (1 - x)), beta * (1 - beta) * (1 - x) * y
        w, u1, u3, u4 = cl.full_invariants(alpha, beta, rho, np.sqrt(rho) * np.cos(theta), T, 0.0)
        r = tc.far_propagator_ratio(beta, y, x, theta, T)
        assert abs(r - u4 / (-T)) < 1e-14
        assert abs(w * u4 / (u1 * u3 * T) - r * (-1 / ((1 - beta) * (1 + y) * x))) < 1e-12
        assert abs(r - 1) <= tc.far_propagator_bound(0.3, T)


def test_where_the_far_propagator_vanishes():
    """The two constraints of "Where the attachment stops". (1) On the product chain of the model the
    far propagator vanishes at x = -1 on a surface, and at the centre x = 0 of the disc at
    y = T (1 - beta)/((T + 1) beta) with the transverse angle 0. (2) On the rotated ray of
    Theorem A, rho = r e^(i psi), x04^2 vanishes at sqrt(r) = c cos(theta)/(2 cos(psi/2)) for a
    real alpha."""
    from scipy.optimize import brentq

    from geocusp import cusp_local as cl

    T, beta, theta = 1.7, 0.3, 0.4
    c = 2 * np.sqrt(T * (1 + T))
    on_surface = lambda y: float(np.real(tc.far_propagator_ratio(beta, y, -1 + 0j, theta, T)))
    y0 = brentq(on_surface, 1e-6, 0.5)
    assert abs(tc.far_propagator_ratio(beta, y0, -1 + 0j, theta, T)) < 1e-12
    assert abs(tc.far_propagator_ratio(0.0, 1.0, -1 + 0j, theta, T)) < 1e-15             # the cusp x_1
    assert abs(tc.far_propagator_ratio(beta, T * (1 - beta) / ((T + 1) * beta), 0j, 0.0, T)) < 1e-14
    rng = np.random.default_rng(1)
    for _ in range(200):                                                                 # nowhere else on |x| = 1
        b, y, phi, th = rng.uniform(0.02, 0.98), 10 ** rng.uniform(-2, 2), rng.uniform(-3.0, 3.0), rng.uniform(0, pi)
        assert abs(tc.far_propagator_ratio(b, y, -np.exp(-1j * phi) * (1 + 0j), th, T)) > 1e-3 * abs(np.sin(phi))
    psi = 1.0
    root = c * np.cos(theta) / (2 * np.cos(psi / 2))
    rho = root ** 2 * np.exp(1j * psi)
    kappa = np.sqrt(rho) * np.cos(theta)
    alpha = float(np.real(-T * (1 - beta) - rho + c * kappa)) / (T + beta)
    assert abs(cl.full_invariants(alpha, beta, rho, kappa, T, 0.0)[3]) < 1e-13
    small = 1e-4 * np.exp(1j * psi)
    assert np.imag(cl.full_invariants(-0.01, beta, small, np.sqrt(small) * np.cos(theta), T, 0.0)[3]) > 0


def test_growth_condition_of_the_attachment_theorem():
    """Theorem A, part 1, needs the weight to grow more slowly than |z|^eta: on the rotated ray the
    density in beta of the modulus behaves like beta^(eta - 1 - p) for z^p, p > 0. At eta = 0.3 the
    exponent is -1.2 for p = 0.5 (not integrable) and -0.7 for p = -0.4. For the weight 1 the
    density is bounded at beta = 1 and falls like |beta|^(eta - 2), so the whole chain converges."""
    eta = 0.3
    exponent = lambda p: np.log(tc.lorentzian_modulus_density(1e-5, eta, 1.0, p)
                                / tc.lorentzian_modulus_density(1e-4, eta, 1.0, p)) / np.log(0.1)
    assert abs(exponent(0.5) + 1.2) < 0.01 and abs(exponent(-0.4) + 0.7) < 0.01
    assert -0.95 < exponent(0.2) < -0.9 and -0.8 < exponent(0.0) < -0.7
    near_one = [tc.lorentzian_modulus_density(b, eta) for b in (1 - 1e-4, 1 + 1e-4)]
    assert 50 < near_one[0] < 60 and 50 < near_one[1] < 60
    far = [tc.lorentzian_modulus_density(b, eta) * abs(b) ** (2 - eta) for b in (1e2, 1e3, -1e3)]
    assert max(far) / min(far) < 1.01
    with pytest.raises(ValueError):
        tc.lorentzian_modulus_density(0.0, eta)


@pytest.mark.parametrize("corner", [1, 2])
def test_far_end_corners_of_the_full_integrand(corner):
    """Proposition T2 (far end): at the far end of an edge piece the dilation about the next cusp has
    the exponent 2 eta and each of the two collinear coordinates the exponent eta. At both corners
    the regulated rectangle equals the torus over (e^(4 pi i eta) - 1)(e^(2 pi i eta) - 1), and the
    torus period tends to (2 pi i)^3 M[F]."""
    f = lambda L: L ** 2 + pi ** 2
    out = tc.far_end_corner(f, 0.3, 1.7, corner)
    assert abs(out["rectangle"] - out["torus_over_factors"]) < 1e-10 * abs(out["rectangle"])
    small = tc.far_end_corner(f, 0.001, 1.7, corner)
    assert abs(small["torus"] / (2j * pi) ** 3 - 2 * pi ** 2 / 3) < 0.1
    for bad in (dict(corner=3), dict(R_Y=0.2), dict(R_b=0.5)):
        with pytest.raises(ValueError):
            tc.far_end_corner(f, 0.3, 1.7, **{"corner": corner, **bad})


def test_weights_holomorphic_near_the_segment_lemma_t4():
    """Lemma T4 of GATE_6_GLOBAL (criteria fixed before the run). On the closed bidisc, every loop point and every
    transverse angle, |L - i phi| stays below the explicit bound e at all three ends and vanishes on the edge divisor.
    A weight with a pole at distance 0.35 from the segment (inside |Im L| < pi, so holomorphic on no strip) then
    satisfies the rectangle-torus identity of Proposition T'' at radii with e < 0.35. Control: at R_Y = 0.02 the
    bidisc reaches the pole and the identity fails (by about 3e-2; that size is not converged in the quadrature
    orders, because the pole then lies on the chain, so only the failure is asserted)."""
    T = 1.7
    phi = np.concatenate([-pi * (1 - np.linspace(0, 1, 81)[:-1] ** 4), pi * (1 - np.linspace(0, 1, 81)[:-1] ** 4)])
    theta = np.linspace(0.0, pi, 7)
    ring = np.exp(2j * pi * np.arange(12) / 12)
    for end, R_b, R_Y in (("near", 0.05, 0.05), ("corner1", 0.1, 0.002), ("corner2", 0.1, 0.002)):
        e = tc.bidisc_excursion_bound(end, R_b, R_Y, T)
        bs = np.concatenate([[0], 0.5 * R_b * ring, R_b * ring])
        Ys = np.concatenate([[0], 0.5 * R_Y * ring, R_Y * ring])
        sampled = max(float(np.max(np.abs(tc.bidisc_excursion(end, b, Ys, phi, theta, T)))) for b in bs)
        on_divisor = float(np.max(np.abs(tc.bidisc_excursion(end, bs, np.zeros_like(bs), phi, theta, T))))
        assert sampled <= e < 0.35 and sampled > 0.6 * e
        assert on_divisor < 1e-13

    pole = 0.35 + 1.0j
    f = lambda L: 1 / (L - pole)                                               # noqa: E731
    res = tc.far_end_corner(f, 0.3, T, corner=1, R_b=0.1, R_Y=0.002)
    assert abs(res["rectangle"] - res["torus_over_factors"]) < 1e-10 * abs(res["rectangle"])
    control = tc.far_end_corner(f, 0.3, T, corner=1, R_b=0.1, R_Y=0.02)
    assert tc.bidisc_excursion_bound("corner1", 0.1, 0.02, T) > 0.35
    assert abs(control["rectangle"] - control["torus_over_factors"]) > 1e-4 * abs(control["rectangle"])


def test_weighted_chart_against_resolved_coordinates():
    """Proposition T3 (the tube): the coordinates of the weighted chart are exact ratios of invariants,
    and on the exceptional divisor y = 0 the chart coordinate a is a multiple of beta/(1 - beta) and
    the cross-ratio is -1/x. So the capped cycle of example 36 is a circle in beta times the unit
    circle of x on that divisor, and the compact chain of Proposition T' is a tube over it."""
    out = tc.chart_dictionary()
    assert max(out["constant_spread"]) < 1e-10 and out["cross_ratio_identity"] < 1e-9
    assert abs(out["constants"][2] - 1) < 1e-10 and abs(out["constants"][0] + out["constants"][1]) < 1e-10
    assert abs(out["constants"][0] ** 2 - out["t"] / out["s"]) < 1e-10
    other = tc.chart_dictionary(angle=2.3)                         # another normalisation of the spinors
    assert abs(other["constants"][0] ** 2 - other["t"] / other["s"]) < 1e-10
    assert abs(other["constants"][2] + 1) < 1e-10 and abs(other["constants"][0] - other["constants"][1]) < 1e-10
    sizes = sorted(out["on_divisor"])
    assert out["on_divisor"][sizes[0]] < 1e-3                      # at |y| = 1e-8
    assert out["on_divisor"][sizes[0]] < out["on_divisor"][sizes[1]] < out["on_divisor"][sizes[2]]


def test_three_corners_carry_the_double_pole_of_an_edge_piece():
    """The edge piece of the full integral (the cube integral of CUSP_LOCAL_MODEL section 11) minus the
    three local torus terms has a single pole only: eta times the difference changes by less than
    a fifth from eta = 0.1 to 0.05 (observed -220.9 i and -241.4 i, converging to about -264 i).
    With one far corner left out it would grow by more than a third."""
    a = tc.edge_piece_against_corners(0.2, 0.1, 1.7)
    b = tc.edge_piece_against_corners(0.2, 0.05, 1.7)
    assert abs(a["eta_times_remainder"].imag + 220.9) < 0.5 and abs(b["eta_times_remainder"].imag + 241.4) < 0.5
    assert abs(b["eta_times_remainder"]) < 1.2 * abs(a["eta_times_remainder"])
    without = [x["eta_times_remainder"] + x["eta"] * x["far"][1] for x in (a, b)]
    assert abs(without[1]) > 1.3 * abs(without[0])
    assert abs(a["far"][0] - a["far"][1]) < 0.02 * abs(a["far"][0])    # the two far corners weigh the same


def test_coordinates_of_the_second_far_corner_are_exact():
    """Proposition T2, corner 2: with alpha = alpha_4 + b Y and |v - v*|^2 = b^2 (T+1-b)(1-x) Y/(T+1),
    x03^2 = b^2 x Y and x04^2 = -(T+1-b) b Y exactly, and x02^2 = -b T/(T+1) at the corner."""
    T = 1.7
    rng = np.random.default_rng(3)
    c, k = 2 * np.sqrt(T * (1 + T)), np.sqrt(T / (T + 1))
    for case in range(100):
        b, Y = 0.2 * rng.uniform(0.1, 1) * np.exp(2j * pi * rng.uniform()), 0.05 * rng.uniform(0.1, 1) * np.exp(2j * pi * rng.uniform())
        if case >= 50:                                   # the same along the whole edge (3,4), 0 < b < T + 1
            b = rng.uniform(0.05, T + 0.9)
        x, theta = -np.exp(-1j * rng.uniform(-3, 3)), rng.uniform(0, pi)
        P2 = (T + 1 - b) * (1 - x) * Y / (T + 1)
        rho = b * b * (k * k + 2 * k * np.sqrt(P2) * np.cos(theta) + P2)          # |v|^2
        kappa = b * (k + np.sqrt(P2) * np.cos(theta))                              # v . e
        alpha = (-T * b - rho + c * kappa) / (T + 1 - b) + b * Y
        beta = 1 - b
        w = -alpha * beta - rho
        x03, x04 = w + alpha, -T * (1 - beta) - alpha * (T + beta) - rho + c * kappa
        assert abs(x03 - b * b * x * Y) < 1e-13 and abs(x04 + (T + 1 - b) * b * Y) < 1e-13
    assert abs((-T * 0.1 - 0.01 * k * k + c * 0.1 * k) / (T + 0.9) * 0.9 + 0.01 * k * k - 0.1 * T / (T + 1)) < 1e-15


def test_the_contour_near_a_cusp_is_the_transverse_dilation_over_the_triangle():
    """The link between the contour of GATE_6_CONTOUR and the chain of Theorem A. Close to a cusp only
    its own frame field is switched on. Over the triangle of the frame (beta >= 0, alpha <= 0) the
    displacement is exactly nu y_perp, so rho -> (1 + i nu)^2 rho: the chain Lambda_psi with
    psi = 2 atan(nu). Outside the triangle there is a longitudinal part as well, and what it adds to
    the imaginary parts of the three near invariants is not positive."""
    from geocusp import feynman_contour as fc
    from geocusp import lorentzian_edges as le

    C = fc.Contour(region="--")
    pm, pp = C.p[0], C.p[1]
    e1, e2 = le._transverse_basis(pm, pp)
    rng = np.random.default_rng(0)
    over, outside, worst, largest = 0, 0, 0.0, -np.inf
    for _ in range(1500):
        alpha, beta = rng.uniform(-0.012, 0.012), rng.uniform(-0.012, 0.012)
        y = (rng.normal() * e1 + rng.normal() * e2) * 10 ** rng.uniform(-4, -1.3)
        x0 = C.x[1] + alpha * pm + beta * pp + y
        m = C.weights(x0)
        if not (m[1] == 1.0 and m[0] == 0 and m[2] == 0 and m[3] == 0):
            continue
        V = C.field(x0)
        if beta >= 0 and alpha <= 0:
            over += 1
            worst = max(worst, np.linalg.norm(V - C.nu * y) / np.linalg.norm(C.nu * y))
        else:
            outside += 1
            largest = max(largest, max(2 * fc.mdot(V - C.nu * y, x0 - C.x[i]) for i in (0, 1, 2)))
    assert over > 200 and outside > 600
    assert worst < 1e-9 and largest <= 0


@pytest.mark.parametrize("corner, position, radius, eta, T", [
    (0, 0.03, 0.05, 0.3, 1.7),       # the near corner
    (0, 0.5, 0.02, 0.3, 1.7),        # the middle of the edge
    (0, 0.95, 0.001, 0.3, 1.7),      # the first far corner, radius of order 1 - beta
    (2, 0.05, 0.02, 0.3, 1.7),       # the second far corner, where two zeros pinch
    (2, 0.6, 0.02, 0.3, 1.7),        # the edge (3,4) away from its corner
    (2, 0.95, 0.02, 0.3, 1.7),
    (0, 0.02, 0.03, 0.1, 0.6),
    (2, 0.08, 0.01, 0.1, 0.6)])
def test_keyhole_chain_in_a_tube_around_the_edge(corner, position, radius, eta, T):
    """Proposition A2: with the full integrand, the chain of real rho over a loop in x, cut at
    |y| = radius, is the product chain (0, radius) x unit circle plus a chain on |y| = radius.
    Two loops are used: the keyhole and arc terms depend on the loop, their difference does not."""
    for f in (lambda L: 1 + 0 * L, lambda L: L ** 2 + pi ** 2, lambda L: np.exp(0.2 * L)):
        out = tc.keyhole_tube(f, eta, T, position, radius, corner)
        assert out["defect"] < 1e-11 * abs(out["keyhole"])
        assert out["rho_imaginary"] < 1e-14                                 # the chain is that of real rho
        assert abs(out["arc"]) > 1e-3 * abs(out["keyhole"])                 # the arc term is really there
        other = tc.keyhole_tube(f, eta, T, position, radius, corner, centre=0.0)
        assert other["defect"] < 1e-11 * abs(other["keyhole"])
        assert abs(other["keyhole"] - out["keyhole"]) > 1e-3 * abs(out["keyhole"])
        assert abs((other["keyhole"] - other["arc"]) - (out["keyhole"] - out["arc"])) < 1e-11 * abs(out["keyhole"])


@pytest.mark.parametrize("corner, position, radius", [(0, 0.03, 0.05), (0, 0.5, 0.02), (0, 0.95, 0.001),
                                                       (2, 0.05, 0.02), (2, 0.5, 0.02)])
def test_keyhole_tube_for_the_timelike_piece_that_works(corner, position, radius):
    """Proposition A2 for s = -1, t = 2.2 > 0, the edge (2,3) piece (CUSP_LOCAL_MODEL section 14): the
    same identity, with x04^2 of the timelike square and, at corner 2, the coordinates on the
    prolongation of the edge (3,4) beyond x_3."""
    for f in (lambda L: 1 + 0 * L, lambda L: L ** 2 + pi ** 2, lambda L: np.exp(0.2 * L)):
        out = tc.keyhole_tube(f, 0.3, -2.2, position, radius, corner)
        assert out["defect"] < 1e-11 * abs(out["keyhole"]) and out["rho_imaginary"] < 1e-14
        assert abs(out["arc"]) > 1e-3 * abs(out["keyhole"])


def test_timelike_piece_invariants_coordinates_and_bounds():
    """For s = -1, t = T > 1: far_propagator_ratio(-T) is x04^2/t of the general invariants; the
    coordinates of corner 2 (v* = -b k e, k = sqrt(T/(T-1))) give x03^2 = b^2 x Y and
    x04^2 = (T-1+b) b Y exactly; both bounds hold; and in the tube the zero of x04^2 lies at real x > 1."""
    from geocusp import cusp_local as cl

    T = 2.2
    cp, kp = 2 * np.sqrt(T * (T - 1)), np.sqrt(T / (T - 1))
    rng = np.random.default_rng(6)
    worst, ratio0, ratio2, margin = 0.0, 0.0, 0.0, np.inf
    for _ in range(1500):
        beta, y = [0.3 * rng.uniform(0.1, 1) * np.exp(2j * pi * rng.uniform()) for _ in range(2)]
        x, th = -np.exp(-1j * rng.uniform(-3, 3)), rng.uniform(0, pi)
        alpha, rho = y * (x + beta * (1 - x)), beta * (1 - beta) * (1 - x) * y
        zeros, coeff, const = cl.general_alpha_zeros(beta, rho, np.sqrt(rho) * np.cos(th), -1.0, T, 0.0)
        worst = max(worst, abs((coeff["u4"] * alpha + const["u4"]) / T - tc.far_propagator_ratio(beta, y, x, th, -T)))
        b, Y = rng.uniform(0.02, 0.98), 0.05 * rng.uniform(0.1, 1) * np.exp(2j * pi * rng.uniform())
        P2 = (T - 1 + b) * (1 - x) * Y / (T - 1)
        rho2, kappa2 = b * b * (kp * kp - 2 * kp * np.sqrt(P2) * np.cos(th) + P2), b * (-kp + np.sqrt(P2) * np.cos(th))
        a = (rho2 - cp * kappa2 - T * b) / (T - 1 + b) + b * Y
        w = -a * (1 - b) - rho2
        u4 = T * b + a * (T - 1 + b) - rho2 + cp * kappa2
        worst = max(worst, abs(w + a - b * b * x * Y), abs(u4 - (T - 1 + b) * b * Y))
        R = 10 ** rng.uniform(-4, -1.5)
        yy, xx = R * rng.uniform() ** 0.3 * np.exp(2j * pi * rng.uniform()), rng.uniform() ** 0.3 * np.exp(2j * pi * rng.uniform())
        r = tc.far_propagator_ratio(b, yy, xx, th, -T)
        ratio0 = max(ratio0, abs(r / (1 - b) - 1) / tc.tube_bound(b, R, -T))
        root = np.sqrt((T - 1 + b) * (1 - xx) * yy / (T - 1)) * np.cos(th)
        rr = kp * kp - 2 * kp * root + (T - 1 + b) * (1 - xx) * yy / (T - 1)
        Wm = ((rr * b - cp * (-kp + root) - T) / (T - 1 + b) + yy) * (1 - b) + b * rr
        u1 = -b * Wm - (1 - b)
        ratio2 = max(ratio2, max(abs(Wm / (T / (T - 1)) - 1), abs(u1 / (-(1 + b / (T - 1))) - 1)) / tc.tube_bound_far(b, R, -T))
        if tc.tube_bound(b, R, -T) < 1:
            rho3 = rng.uniform(0, 2 * b * (1 - b) * R)
            a4 = (rho3 - cp * np.sqrt(rho3) * np.cos(th) - T * (1 - b)) / (T - b)
            margin = min(margin, (a4 - rho3 / (1 - b)) / (a4 + rho3 / b) - 1)
    assert worst < 1e-13 and ratio0 <= 1 and ratio2 <= 1 and margin > 0


def test_strip_needed_for_the_tube():
    """The hypothesis of Proposition A2 ties the radius to the strip of f: in the tube Im L reaches
    pi + asin(radius) + asin(bound). With a pole at L = i (pi + 0.02) the identity fails at
    beta = 0.5, radius 0.02; with the pole at i (pi + 0.04) it holds."""
    bad = tc.keyhole_tube(lambda L: 1 / (L - 1j * (pi + 0.02)), 0.3, 1.7, 0.5, 0.02)
    good = tc.keyhole_tube(lambda L: 1 / (L - 1j * (pi + 0.04)), 0.3, 1.7, 0.5, 0.02)
    assert bad["defect"] > 1e-3 * abs(bad["keyhole"]) and good["defect"] < 1e-11 * abs(good["keyhole"])


@pytest.mark.parametrize("beta, rho, theta", [(0.5, 0.003, 0.4), (0.03, 0.0005, 2.1), (0.95, 2e-5, 1.0)])
def test_real_line_against_the_loop_at_one_slice(beta, rho, theta):
    """Part 1 of Proposition A2: at fixed beta, small rho and transverse angle, the integral over
    real alpha with -i0 equals the integral over a loop in the unit disc of x, for two loops."""
    T = 1.7
    for f in (lambda L: 1 + 0 * L, lambda L: L ** 2 + pi ** 2, lambda L: np.exp(0.2 * L)):
        out = tc.slice_integrals(f, T, beta, rho, theta)
        assert out["zeros"][0] < out["zeros"][1] < out["zeros"][3] and out["zeros"][2] < out["zeros"][3]
        assert out["difference"] < 1e-9 * abs(out["real_line"])
        other = tc.slice_integrals(f, T, beta, rho, theta, centre=0.0)
        assert abs(other["loop"] - out["real_line"]) < 1e-9 * abs(out["real_line"])
    with pytest.raises(ValueError):
        tc.slice_integrals(lambda L: L, T, 1.2, rho, theta)


def test_keyhole_term_against_the_position_space_integrand():
    """The keyhole term of `keyhole_tube` is the integral of rho^eta t f(L)/(x01^2 x02^2 x03^2 x04^2)
    d alpha d rho over the chain of real rho, by Lemma T1: here that integral is computed from the
    invariants of `cusp_local`, on nodes of its own, and compared."""
    from geocusp import cusp_local as cl

    eta, T, beta, radius, centre = 0.3, 1.7, 0.5, 0.02, 0.3
    f = lambda L: L ** 2 + pi ** 2
    theta, w_theta = tc._transverse(eta, 24)
    phi, w_phi = tc._legendre(400, -pi, pi)
    x = centre - (1 - centre) * np.exp(-1j * phi)
    dx = 1j * (1 - centre) * np.exp(-1j * phi) * w_phi
    u, wu = tc._legendre(60, 0.0, 1.0)
    lam = radius * u ** (1 / eta)                                         # d lam lam^(eta-1) = radius^eta du/eta
    y = (lam[None, :] * np.exp(-1j * np.angle(1 - x))[:, None])[..., None]
    X = x[:, None, None]
    alpha, rho = y * (X + beta * (1 - X)), beta * (1 - beta) * (1 - X) * y
    w, u1, u3, u4 = cl.full_invariants(alpha, beta, rho, np.sqrt(rho) * np.cos(theta), T, 0.0)
    L = np.log(-1 / X) - np.log(1 - beta) - np.log1p(y) + np.log(u4 / (-T))
    form = rho ** eta * (-T) * f(L) / (w * u1 * u3 * u4) * (-beta * (1 - beta) * y)      # times dy dx
    inner = np.tensordot(form * y ** (1 - eta), w_theta, axes=([-1], [0]))                # per y^(eta-1) dy
    direct = np.einsum("i,j,ij->", dx * np.exp(-1j * eta * np.angle(1 - x)), wu * radius ** eta / eta, inner)
    out = tc.keyhole_tube(f, eta, T, beta, radius, 0, centre)
    assert abs(direct - (-beta ** (eta - 1) * (1 - beta) ** eta) * out["keyhole"]) < 1e-6 * abs(direct)


def test_bound_along_the_edge_34_and_the_remaining_charts():
    """`tube_bound_far` bounds the two factors that must not vanish, and the local forms quoted for
    the charts outside the tube are exact."""
    T = 1.7
    rng = np.random.default_rng(2)
    c, k = 2 * np.sqrt(T * (1 + T)), np.sqrt(T / (T + 1))
    largest = 0.0
    for _ in range(4000):
        b, R = rng.uniform(0.02, 0.98), 10 ** rng.uniform(-4, -1.5)
        Y = R * rng.uniform() ** 0.3 * np.exp(2j * pi * rng.uniform())
        x = rng.uniform() ** 0.3 * np.exp(2j * pi * rng.uniform())
        root = np.sqrt((T + 1 - b) * (1 - x) * Y / (T + 1)) * np.cos(rng.uniform(0, pi))
        rr = k * k + 2 * k * root + (T + 1 - b) * (1 - x) * Y / (T + 1)
        W = ((-T - b * rr + c * (k + root)) / (T + 1 - b) + Y) * (1 - b) + b * rr
        u1 = -b * W - (1 - b)
        largest = max(largest, max(abs(W * (T + 1) / T - 1), abs(u1 / (-(1 - b / (T + 1))) - 1)) / tc.tube_bound_far(b, R, T))
    assert 0.5 < largest <= 1
    assert all(tc.remaining_charts().values())


def test_keyhole_tube_against_the_corner_integrals_and_its_checks():
    """The product part is the inner integral of Propositions T' and T2 at a fixed position, and the
    function refuses a tube in which the far propagator could vanish."""
    eta, T, f = 0.3, 1.7, lambda L: np.exp(0.2 * L)
    lam, w = tc._segment(0.05, eta, 14)
    near = np.dot(w, tc._full_part(np.full(lam.shape, 0.03, dtype=complex), lam.astype(complex), f, eta, T))
    out = tc.keyhole_tube(f, eta, T, 0.03, 0.05)
    assert abs(out["product"] * (1 - 0.03) ** eta + near) < 1e-9 * abs(near)
    lam, w = tc._segment(0.02, eta, 14)
    far = np.dot(w, tc._far_corner_part(2, np.full(lam.shape, 0.05, dtype=complex), lam.astype(complex), f, eta, T))
    out = tc.keyhole_tube(f, eta, T, 0.05, 0.02, corner=2)
    assert abs(out["product"] + far) < 1e-6 * abs(far)
    assert tc.tube_bound(0.03, 0.05, 1.7) < 1 < tc.tube_bound(0.3, 0.5, 1.7)
    for bad in (dict(position=0.3, radius=0.5), dict(position=0.5, radius=0.02, centre=0.5),
                dict(position=0.5, radius=0.02, corner=1), dict(position=0.5, radius=0.3, corner=2),
                dict(position=1.2, radius=0.001, corner=2)):
        with pytest.raises(ValueError):
            tc.keyhole_tube(f, eta, T, **bad)


def test_attachment_report_for_the_solver():
    out = tc.attachment_report(0.2, 0.3, 1.7)
    assert out["near_corner"]["difference"] < 1e-10 and out["near_corner"]["bound_on_far_propagator"] < 1
    assert all(row["difference"] < 1e-10 for row in out["far_corners"])
    assert len(out["keyhole_tube"]) == 5 and all(row["defect"] < 1e-10 for row in out["keyhole_tube"])
    assert out["one_slice"]["difference"] < 1e-8 * abs(complex(*out["one_slice"]["real_line"]))
    assert abs(out["weighted_chart"]["constants"][0][0] ** 2 - out["weighted_chart"]["t_over_s"]) < 1e-9
    growth = out["theorem_A_growth"]
    assert growth["integrable_at_the_cusp"] and abs(growth["density_exponent_in_beta"] - growth["expected"]) < 0.03
    assert max(out["constraints"][k] for k in ("far_propagator_at_centre_of_disc",
                                               "far_propagator_at_x_minus_one_cusp_1",
                                               "x04_squared_on_rotated_ray")) < 1e-12
    assert "edge_piece" not in out
    with pytest.raises(ValueError):
        tc.attachment_report(0.2, 0.7)


def test_report_and_argument_checks():
    out = tc.report(etas=(0.1,), R=0.4)
    assert all(out["identities"].values()) and abs(out["circle_mean"] - 2 * pi ** 2 / 3) < 1e-12
    assert out["rows"][0]["difference"] < 1e-6
    for bad in (dict(eta=0.0), dict(eta=1.2), dict(R=1.0), dict(R=0.0)):
        with pytest.raises(ValueError):
            tc.decomposition(lambda L: L, **{"eta": 0.3, "R": 0.5, **bad})


def test_far_end_corner_tori_are_tubes_over_the_geometric_cycle():
    """Proposition T-quadruple-prime: in the weighted chart at x3 the far-end corner tori have a, d, z equal to
    constants times b, b Y and -x to leading order, so they are tubes over the geometric cycle on the exceptional
    divisors of the two edges at x3; the deviations decrease like the square root of the size."""
    for corner in (1, 2):
        dev = tc.far_end_chart_dictionary(corner, sizes=(1e-4, 1e-6), points=30)["deviations"]
        assert dev[1e-6]["a"] < 1e-2 and dev[1e-6]["z"] < 1e-2 and dev[1e-4]["d"] < 1e-4, (corner, dev)
        assert dev[1e-6]["a"] < 0.3 * dev[1e-4]["a"] and dev[1e-6]["z"] < 0.3 * dev[1e-4]["z"], (corner, dev)


def test_far_corner_chart_is_exact_on_the_edge_divisor():
    """Lemma T3, part 1: on Y = 0 the chart at x3 is exact, with a Moebius factor in b (corner 1: b/(1-b), corner 2:
    b/(T+1-b)) and z = -x; the leading-order linear form of Proposition T-quadruple-prime misses by order |b|. Criteria
    fixed before the first run: at |Y| = 1e-10 spread, square and z within 1e-3; the linear form off by at least 0.05
    at |b| = 0.25; the spreads fall by a factor 3 to 30 from |Y| = 1e-8 to 1e-10 (the sqrt law)."""
    res = tc.edge_divisor_chart_check()
    for corner, rows in res["corners"].items():
        for b in (0.1, 0.25):
            r = rows[(1e-10, b)]
            assert r["spread"] <= 1e-3 and r["square"] <= 1e-3 and r["z"] <= 1e-3, (corner, b, r)
            assert 3 <= rows[(1e-8, b)]["spread"] / r["spread"] <= 30, (corner, b)
        assert rows[(1e-10, 0.25)]["linear_spread"] >= 0.05, corner


def test_compact_tori_have_degree_one_onto_the_tube():
    """Each compact torus covers the (a, z, d) torus once: degree -1 at the near end and +1 at both far-end corners in
    each chart's own convention (b, beta, y, Y counterclockwise, x clockwise). With the orientation of the Lorentzian
    chain the far tori enter with b clockwise, so all three have degree -1; the pull-back of t Omega_0 is
    -F dlog a dlog z dlog d at all three ends, so degree times residue sign is +1 everywhere."""
    deg = tc.torus_degrees(n=16)
    assert abs(deg["near"] + 1) < 1e-6
    assert abs(deg["far corner 2"] - 1) < 1e-6 and abs(deg["far corner 1"] - 1) < 1e-6


def test_near_end_unit_is_plus_example36_tube():
    """Amendment (c): the Lorentzian near-end compact chain (with the real transverse circle) is +1 times the tube over
    example 36's capped cycle, in example 36's own chart and orientation. The local complement has H_4 = Z, detected
    by the twistor form, so equal periods mean homologous chains. Criteria fixed before the first run: example 36's
    tube gives (2 pi i)^4 to 1e-6; the Lorentzian chain an integer of modulus 1 to 1e-6; and the chart forms at the
    other cusps, cyclic and reflected, equal the form of (Z1, Z2, Z3, Z4) (to 1e-7 here: finite-difference noise).
    Classes in H_4(U; Z) at eta = 0, single-valued F."""
    rep = tc.example36_orientation(n=8)
    assert abs(rep["example36"] - 1) < 1e-6
    assert abs(rep["lorentzian"] - round(rep["lorentzian"].real)) < 1e-6 and abs(abs(rep["lorentzian"]) - 1) < 1e-6
    assert rep["eps"] == 1
    for value, spread in rep["chart_ratios"].values():          # exactly 1; finite differences give ~1e-8
        assert abs(value - 1) < 1e-7 and spread < 1e-7


def test_near_end_chain_is_the_lifted_tube_for_weights_with_branches():
    """At eta = 0, on the cover where log z is single-valued (near the segment Re L = 0, |Im L| <= pi), H_4 = Z is
    generated by the lifted capped tube, and the near-end chain lifts to a closed chain there. Criteria fixed before
    the first run: for z^p at five exponents (one complex) and for log^2 z + pi^2 and log^4 z, both periods equal
    (2 pi i)^4 M[F] to 1e-7; and the chain's L stays near the segment (|Re L| < 0.3, |Im L| < pi + 0.05)."""
    rep = tc.near_end_lifted_periods(n=8, nxi=16, R=0.02)
    for side in ("lorentzian", "example36"):
        for value in rep[side].values():
            assert abs(value - 1) < 1e-7
    assert rep["max_abs_re_L"] < 0.3 and rep["max_im_L_minus_pi"] < 0.05


def test_far_end_tori_are_the_lifted_tube_for_weights_with_branches():
    """The two far-end corner tori (at x3) on the cover where log z is single-valued. Criteria fixed before the run
    (the second run; the first, with the wrong lift and then at larger tori, is recorded in GATE_6_GLOBAL, "Weights
    with branches"): at radii 0.002 and 0.0008, both corners give ratio 1 to 1e-6 for F = 1, z^p at five exponents
    (one complex), log^2 z + pi^2 and log^4 z, and L stays near the unit-circle segment on the quadrature nodes
    (|Re L| < 0.3, |Im L| < pi + 0.05)."""
    with pytest.raises(ValueError):
        tc.far_end_lifted_periods(1, region="-+", angle=1.1)
    for corner in (1, 2):
        rep = tc.far_end_lifted_periods(corner, n=8, nxi=16)
        assert all(abs(v - 1) < 1e-6 for v in rep["ratios"].values()), rep["ratios"]
        assert rep["max_abs_re_L"] < 0.3 and rep["max_im_L_minus_pi"] < 0.05


def test_transverse_segment_lift():
    """Lemma P (GATE_6_GLOBAL section 7): the transverse fibre of X' over the reduced space Z is a segment.
    Criteria fixed before the run:
    - its weight is pi^(eta+1/2)/Gamma(eta+1/2) sigma^(eta-1/2), to 1e-12 (a consistency check of the constant);
    - sigma^(eta-1/2) d kappa d sigma = rho^eta sin^(2 eta) theta d rho d theta at complex points, to 1e-20, up to
      the branches of the powers (a factor e^(i pi k eta));
    - one turn of sigma reverses the segment and multiplies mu^(eta-1) by e^(2 pi i eta), so the factor with the
      orientation is -e^(2 pi i eta), the monodromy of sigma^(eta-1/2), to 1e-25;
    - the points of the corner-2 chain of Proposition T'' lie on segments over Z (t real, |t| <= 1,
      mu = sigma (1 - t^2)) with its two invariants exact, to 1e-25;
    - and alpha varies over a corner-2 disc (relative spread above 1e-6): the disc centred at kappa = 0 does not
      carry that chain, which is why the lift is stated over Z."""
    out = tc.transverse_segment_checks()
    assert out["constant"] < 1e-12
    assert out["jacobian"] < 1e-20
    assert out["monodromy_point"] < 1e-25 and out["monodromy_factor"] < 1e-25
    assert out["corner2_on_segments"] < 1e-25 and out["corner2_invariants"] < 1e-25
    assert out["corner2_alpha_spread"] > 1e-6


def test_tube_joins_reproduce_the_real_line():
    """Lemma A‴ (GATE_6_GLOBAL section 7): A″'s loop inside the tube around (2,3), R's keyhole outside it and the
    arcs of the tube boundary between them give the integral over the real alpha line, in all four cases (lips
    across the boundary, R's circle across it, the keyhole outside, no chord), for z^0.2 and log^2 z + pi^2. Leaving
    out the arcs, or exchanging the branches of the two lips, must change the value."""
    out = tc.tube_join_survey()
    assert out["cases"] == ["circle straddles", "keyhole outside", "lips cross", "no chord"]
    assert out["largest_error"] <= 1e-7
    for row in out["rows"]:
        if row["case"] != "no chord":
            assert row["without_arcs"] > 1e-4
        assert row["lips_exchanged"] > 1e-4


def test_other_edge_piece_is_the_relabelled_first_piece():
    """Lemma O: a slice of the edge piece -T < beta < 0, computed directly with the -i0 of each invariant, equals
    T^-2 times the slice of the edge piece 0 < beta' < 1 of the relabelled square (T' = 1/T) with the weight f(-L);
    with f(L) in place of f(-L) it does not."""
    worst, control = 0.0, np.inf
    for T in (0.5, 1.7, 4.0):
        for bt in (-0.1, -0.5, -0.9):
            for rho, theta in ((1e-3, 0.3), (0.05, 2.0)):
                for p in (0.2, -0.35, 0.25 + 0.3j):
                    out = tc.other_piece_slice(lambda L: np.exp(p * L), T, bt * T, rho, theta)
                    assert 0 < out["point"][1] < 1 and out["transverse"] >= -1e-12
                    worst = max(worst, abs(out["direct"] - out["relabelled"]) / abs(out["direct"]))
                out = tc.other_piece_slice(lambda L: np.exp(0.2 * L), T, bt * T, rho, theta)
                wrong = tc.slice_integrals(lambda L: np.exp(0.2 * L), *out["point"])["real_line"] / T ** 2
                control = min(control, abs(wrong - out["direct"]) / abs(out["direct"]))
    assert worst <= 1e-9
    assert control > 1e-3


def test_keyhole_chain_ends_meet_only_positive_divisors():
    """Proposition W: orders of the boundary functions at the ends of the lifted keyhole chain (T = 1.7), the chart
    at P0, and controls that must fail."""
    import mpmath as mp
    order = lambda fam, inf: tc.boundary_orders(fam, at_infinity=inf)
    names = ("T1", "T2", "T3", "T4", "Tinf", "Y")
    cases = {
        "lips at infinity": (lambda t: (1 / t, mp.mpf("0.3"), mp.mpf("0.4")), True, (0, 0, 0, 0, 1, 1)),
        "P0": (lambda t: (1 / t ** 2, t, mp.mpf("0.4")), True, (1, 1, 0, 0, 2, 2)),
        "P1": (lambda t: (1 / t, 1 - t, mp.mpf("0.4")), True, (0, 0, 1, 0, 1, 1)),
        "L3": (lambda t: (mp.mpf("0.4"), 1 - t, mp.mpf("0.4") * t * t), False, (0, 0, 1, 0, 0, 1)),
        "rho to 0": (lambda t: (mp.mpf("0.3"), mp.mpf("0.5"), t), False, (0, 0, 0, 0, 0, 0.5)),
    }
    for name, (fam, inf, pred) in cases.items():
        got = order(fam, inf)
        assert all(abs(got[k] - v) < 0.05 for k, v in zip(names, pred)), (name, got)
    # the chart at P0: T2's strict transform is avoided (transverse^2 / |B| -> 0, 2 T1 / B -> 1)
    pt = tc.chain_point_boundary(mp.mpf(10) ** 16, mp.mpf("1e-8"), mp.mpf("0.4"), at_infinity=True)
    ratio = sum(abs(v) ** 2 for v in pt["transverse"]) / abs(pt["B"])
    assert ratio < 1e-20 and abs(2 * pt["T1"] / pt["B"] - 1) < 1e-10
    # control: points with beta < 0 running into T2's strict transform
    a = mp.mpf(10) ** 8
    ctl = tc.chain_point_boundary(a, -mp.mpf("0.4") / a + a ** -3, mp.mpf("0.4"), at_infinity=True)
    assert sum(abs(v) ** 2 for v in ctl["transverse"]) / abs(ctl["B"]) > 1e3
    # I is not reached on the lips: |B| <= 1; control rho = alpha^2 runs to I
    for beta in (0.05, 0.5, 0.95):
        al = mp.mpf(10) ** 6
        assert abs(tc.chain_point_boundary(al, beta, (1 - beta) * al * 0.999, at_infinity=True)["B"]) <= 1
    assert abs(tc.chain_point_boundary(mp.mpf(10) ** 6, 0.5, mp.mpf(10) ** 12, at_infinity=True)["B"]) > 1e5


def test_face_torus_terms_lemma_v_and_corrected_actions():
    """Lemma V and the corrected actions (after Proposition W). Proposition W's b moves |u3| near L3, fails to commute
    with c, and moves |B| near P0; b~ does none of these. Swept faces predicted to carry no holomorphic 5-form give a
    normalised determinant of 0 to working precision; two controls must not."""
    import mpmath as mp
    act = tc.boundary_action
    with mp.workdps(40):
        rng = np.random.default_rng(3)
        th, ph = mp.mpf("0.9"), mp.mpf("1.7")
        for _ in range(10):
            a = mp.mpf(rng.uniform(0.05, 2.0))
            k, n, m = [mp.mpf(v) for v in rng.normal(size=3) * 0.01]
            rho = k * k + n * n + m * m
            U = mp.mpf("1e-3") * mp.expj(rng.uniform(0, 6.28))
            x = [a, 1 - (U + rho) / a, k, n, abs(m)]
            u3 = lambda y: (1 - y[1]) * y[0] - (y[2] ** 2 + y[3] ** 2 + y[4] ** 2)
            dist = lambda p, q: mp.sqrt(sum(abs(pi - qi) ** 2 for pi, qi in zip(p, q)))
            assert abs(abs(u3(act("b", th, x))) / abs(U) - 1) > 1e-4
            assert dist(act("b", th, act("c", ph, x)), act("c", ph, act("b", th, x))) > 1e-9
            assert abs(abs(u3(act("bt", th, x))) / abs(U) - 1) < 1e-30
            assert dist(act("bt", th, act("c", ph, x)), act("c", ph, act("bt", th, x))) < 1e-30
            for other in ("a", "E", "I"):
                assert dist(act("bt", th, act(other, ph, x)), act(other, ph, act("bt", th, x))) < 1e-30
        eps = mp.mpf("1e-3")
        T, C = mp.mpf("1.7"), mp.sqrt(mp.mpf("1.7") * mp.mpf("2.7"))
        sph = lambda r, c1, c2: [r * mp.cos(c1), r * mp.sin(c1) * mp.cos(c2), r * mp.sin(c1) * mp.sin(c2)]
        zero_rows = {   # F0 (beta = 0, (kappa, nu, m) real) under the actions that keep {beta = 0} or with m real
            "F0 at Y, b": lambda s: act("b", s[0], [s[1] + 1j * s[2], 0, s[3], s[4], eps]),
            "F0 at Y, b~": lambda s: act("bt", s[0], [s[1] + 1j * s[2], 0, s[3], s[4], eps]),
            "F0 at E12": lambda s: act("E", s[0], [s[1] + 1j * s[2]] + [0] + sph(eps, s[3], s[4])),
            "F0 at I": lambda s: act("I", s[0], [s[1] + 1j * s[2]] + [0] + sph(1 / eps, s[3], s[4])),
        }
        for name, psi in zero_rows.items():
            for _ in range(4):
                s = [mp.mpf(v) for v in (rng.uniform(0, 6.28), rng.uniform(0.3, 3), rng.uniform(0.3, 3),
                                         rng.uniform(0.3, 2.8), rng.uniform(0.3, 2.8))]
                assert tc.sweep_normalised_determinant(psi, s) < 1e-15, name
        # controls: a solid lip (real base point, real alpha) at Y under b~; F0 at T_inf under a
        def lip(s):
            beta, rho = s[1], s[2]
            sig = rho * mp.sin(s[3]) ** 2
            t = mp.sqrt(1 - eps ** 2 / sig)
            k, ss = mp.sqrt(rho) * mp.cos(s[3]), mp.sqrt(sig)
            return act("bt", s[0], [(s[4] + rho) / (1 - beta), beta, k, ss * t, ss * mp.sqrt(1 - t * t)])
        def f0_inf(s):
            r = mp.sqrt(s[2] / eps)
            return act("a", s[0], [mp.expj(s[1]) / eps, 0] + sph(r, s[3], s[4]))
        for psi, draw in ((lip, lambda: (rng.uniform(0, 6.28), rng.uniform(0.2, 0.8), rng.uniform(0.05, 1),
                                         rng.uniform(0.3, 2.8), rng.uniform(0.1, 3))),
                          (f0_inf, lambda: (rng.uniform(0, 6.28), rng.uniform(0, 6.28), rng.uniform(0.3, 0.6),
                                            rng.uniform(0.3, 2.8), rng.uniform(0.3, 2.8)))):
            vals = [tc.sweep_normalised_determinant(psi, [mp.mpf(v) for v in draw()]) for _ in range(4)]
            assert sorted(vals)[1] > 1e-6


def test_f0_torus_terms_at_infinity():
    """Proposition W', F0 at I. The tube functions near I and P0 are invariant under the actions of I, T_inf, Y
    and E12, and I's function is N/rho on F0 also where chi < 1. Where ||(kappa, nu, m)|| >= |alpha| and
    chi = 1 the {I,Y} term carries no holomorphic 5-form; with the l2 norm of (alpha, kappa, nu,
    m) in place of the max it does (control). Where |alpha| is the larger, the {I,Y} density is
    T^-p eps^(2 eta + 5) A^(2 eta - 2), A = |alpha| (the first count, eps^4 in W, missed a cancellation and failed),
    and the {I, T_inf, Y} density is T^-p 2^(2 - 2 eta) eps^(6 - 2 eta), both up to O(eps)."""
    import mpmath as mp
    act = tc.boundary_action
    with mp.workdps(40):
        rng = np.random.default_rng(15)
        T, p, eta = mp.mpf("1.7"), mp.mpf("-0.3"), mp.mpf("0.2")
        for scale in (mp.mpf(10) ** 5, mp.mpf(10) ** -2):
            for _ in range(5):
                v = [mp.mpc(*rng.normal(size=2)) * scale for _ in range(5)]
                x = [mp.mpc(*rng.normal(size=2)) * 10 ** 5] + v[1:] if scale < 1 else v
                g0 = tc.tube_functions_near_infinity(x)
                for name in ("I", "a", "bt", "E"):
                    g1 = tc.tube_functions_near_infinity(act(name, mp.mpf(rng.uniform(0, 6.28)), x))
                    assert max(abs(g1[k] / g0[k] - 1) for k in g0) < 1e-30, name
        for chi in (0, mp.mpf("0.4"), 1):      # on F0, I's function is N/rho also where the cut-off chi < 1
            x = [mp.mpc(3e-6, 1e-6), 0] + [mp.mpf(v) for v in rng.normal(size=3) * 1e3]
            rho = x[2] ** 2 + x[3] ** 2 + x[4] ** 2
            assert abs(tc.tube_functions_near_infinity(x, chi)["I"] * rho / mp.sqrt(rho) - 1) < 1e-30
        eps = mp.mpf("1e-3")

        def kappa_region(s):
            r = mp.sqrt(eps ** -2 - 1)
            return act("bt", s[1], act("I", s[0], [s[2] + 1j * s[3], 0, r * mp.cos(s[4]), r * mp.sin(s[4]), 1]))

        def l2_control(s):
            A = s[3]
            rho = (1 + mp.sqrt(1 + 4 * eps ** 2 * A ** 2)) / (2 * eps ** 2)
            m = eps ** 2 * rho
            r = mp.sqrt(rho - m * m)
            return act("bt", s[1], act("I", s[0], [A * mp.expj(s[2]), 0, r * mp.cos(s[4]), r * mp.sin(s[4]), m]))
        for _ in range(4):
            A, ph = rng.uniform(0.05, 1.0) / 1e-3, rng.uniform(0, 6.28)
            s = [mp.mpf(v) for v in (rng.uniform(0, 6.28), rng.uniform(0, 6.28), A * np.cos(ph), A * np.sin(ph),
                                     rng.uniform(0, 6.28))]
            x = kappa_region(s)
            g = tc.tube_functions_near_infinity(x)
            assert abs(g["I"] / eps - 1) < 1e-30 and abs(g["Y_I"] / eps - 1) < 1e-30
            assert tc.sweep_normalised_determinant(kappa_region, s) < 1e-15
        ctrl = [tc.sweep_normalised_determinant(l2_control, [mp.mpf(v) for v in (
            rng.uniform(0, 6.28), rng.uniform(0, 6.28), rng.uniform(0, 6.28), rng.uniform(0.05, 1.0) / 1e-3,
            rng.uniform(0, 6.28))]) for _ in range(4)]
        assert sorted(ctrl)[1] > 1e-8
        eps = mp.mpf("1e-5")

        def alpha_region(s):           # {I,Y}: |B| = 1/eps, |m/alpha| = eps, s = (theta_I, theta_Y, phi, A, omega)
            A = s[3]
            rho, m = A / eps, eps * A
            r = mp.sqrt(rho - m * m)
            return act("bt", s[1], act("I", s[0], [A * mp.expj(s[2]), 0, r * mp.cos(s[4]), r * mp.sin(s[4]), m]))

        def triple(s):                 # {I, T_inf, Y}: |alpha| = 1/(2 eps^2), |B| = 1/eps, m = eps |alpha|
            A = 1 / (2 * eps ** 2)
            rho, m = A / eps, eps * A
            r = mp.sqrt(rho - m * m)
            x = [A * mp.expj(s[3]), 0, r * mp.cos(s[4]), r * mp.sin(s[4]), m]
            return act("bt", s[2], act("a", s[1], act("I", s[0], x)))
        for _ in range(4):
            A = mp.exp(mp.mpf(rng.uniform(np.log(1e5), np.log(5e9))))
            s = [mp.mpf(rng.uniform(0, 6.28)) for _ in range(3)] + [A, mp.mpf(rng.uniform(0, 6.28))]
            g = tc.tube_functions_near_infinity(alpha_region(s))
            assert abs(g["I"] / eps - 1) < 1e-30 and abs(g["Y_I"] / eps - 1) < 1e-30 and g["inf"] >= eps
            dens = tc.sweep_density(alpha_region, s, p, eta, T)
            assert abs(dens / (T ** -p * eps ** (2 * eta + 5) * A ** (2 * eta - 2)) - 1) < 1e-3
            s3 = [mp.mpf(rng.uniform(0, 6.28)) for _ in range(5)]
            g = tc.tube_functions_near_infinity(triple(s3))
            assert max(abs(g[k] / eps - 1) for k in ("I", "Y_I", "inf")) < 1e-30
            dens = tc.sweep_density(triple, s3, p, eta, T)
            assert abs(dens / (T ** -p * 2 ** (2 - 2 * eta) * eps ** (6 - 2 * eta)) - 1) < 1e-3


def test_im_L_on_the_chains_for_superposed_weights():
    """Proposition F: Fubini on each chain needs sup |Im L| below the weight's strip. Bounds fixed before run 8:
    the slice's tilted real line within 2 pi, K's keyhole lips at exactly |Im L| = pi and its circle within pi, the
    loops H inside A''s tube within 2 pi + 0.43. R''s keyhole next to x3, on the default boxes at radial <= 0.05
    and where the circle meets R''s quarter condition, within pi + 0.39 on the physical branch (the chart's zeta
    is -z). These are samples, not the ranges of the whole chains: at the largest admissible radii the internal
    review found about pi + 0.54 next to x3 and 4.40 on the loops, all below 2 pi."""
    for T in (0.6, 1.7, 5.59):
        r = tc.im_L_ranges(T, points=40, seed=8)
        assert r["line"] <= 2 * np.pi + 1e-9
        assert r["lips"] < 1e-12 and r["circle"] <= np.pi + 1e-9
        assert r["loop"] <= 2 * np.pi + 0.43
        assert r["x3"] <= np.pi + 0.39 and r["x3_sign"] < 1e-12


def test_quarter_claim_at_complex_base_points():
    """Lemma Q: the closed form of c(b) against explicit vectors, the lower bound, and the quarter claim on the disc
    |b| <= R_x for an admissible parameter set; A1 = 1 at T = 10 must fail."""
    rng = np.random.default_rng(5)
    for _ in range(40):
        T = float(rng.choice([0.3, 1.7, 10.0]))
        b = 0.1 * np.sqrt(rng.uniform()) * np.exp(2j * np.pi * rng.uniform())
        P, th = 10 ** rng.uniform(0, 3), rng.uniform(0, np.pi)
        a, v = complex(tc.quarter_complex_c(b, P, th, T)), tc.quarter_complex_c_from_vectors(b, P, th, T)
        assert abs(a - v) <= 1e-10 * abs(v)
    T, RY = 1.7, 0.02
    k = np.sqrt(T / (T + 1))
    c1 = 0.041
    assert k - np.sqrt(c1) > np.sqrt(c1 / 2 + RY) and c1 > 2 * RY
    Rx = 0.1
    A1 = 1.01 * (k + np.sqrt(c1)) ** 2 / (1 - Rx)
    assert Rx ** 2 * A1 <= RY
    r0 = RY / (5 * (1 + A1))
    bs = np.concatenate([[0j]] + [f * Rx * np.exp(1j * np.linspace(0, 2 * np.pi, 48, endpoint=False)) for f in (.5, 1)])
    B, PP, TH = np.meshgrid(bs, np.geomspace(A1, 1e6, 200), np.linspace(0, np.pi, 91), indexing="ij")
    c = tc.quarter_complex_c(B, PP, TH, T)
    lower = (T + 1) / (T + 1 + Rx) * ((np.sqrt((1 - Rx) * PP) - k) ** 2 - 0.289 * Rx ** 2 * PP)
    assert np.all(lower <= np.abs(c) * (1 + 1e-12))
    assert np.max(4 * r0 * (1 + PP) / np.abs(c)) <= 1
    assert np.min(np.real(c) / np.abs(c)) > 0.68
    Tc = 10.0
    kc = np.sqrt(Tc / (Tc + 1))
    Bc, Pc, THc = np.meshgrid(bs, np.geomspace(1.0, 1e3, 100), np.linspace(0, np.pi, 91), indexing="ij")
    assert np.max(4 * RY / (5 * 2) * (1 + Pc) / np.abs(tc.quarter_complex_c(Bc, Pc, THc, Tc))) > 1


def test_quarter_claim_b_chart_with_the_sweep():
    """Lemma Q, b-chart (P0 <= A1, c0 >= c1): along Lemma M's sweep v = v0 + chi (phi_b(v0) - v0) the zero of x04^2
    obeys |c| >= theta_T ((1 - |s-1|) sqrt(c0) - |delta| sqrt(P0))^2, equals c0 on the affine part, keeps R's circle
    within a quarter and cos arg c >= 0.6. In the lambda-chart the sharper bound theta_T (sqrt((1-R_x)P) - k)^2 holds.
    Control: R_x^2 A1 > R_Y (R_Y = 1e-4, R_x = 0.1) must break the quarter claim beyond the sweep."""
    def sweep(T, RY, c1, Rx, A1, chis):
        k = np.sqrt(T / (T + 1))
        r0 = RY / (5 * (1 + A1))
        P0, th = np.meshgrid(np.geomspace(1e-3, A1, 300), np.linspace(0, np.pi, 181), indexing="ij")
        c0 = P0 - 2 * k * np.sqrt(P0) * np.cos(th) + k * k
        keep = c0 >= c1
        P0, th, c0 = P0[keep], th[keep], c0[keep]
        v0 = np.stack([np.sqrt(P0) * np.cos(th), np.sqrt(P0) * np.sin(th)])
        ke = np.array([[k], [0.0]])
        out = []
        for b in np.concatenate([[0j]] + [f * Rx * np.exp(1j * np.linspace(0, 2 * np.pi, 48, endpoint=False))
                                          for f in (.5, 1)]):
            s, sq = np.sqrt((T + 1 - b) / (T + 1)), np.sqrt(1 - b)
            for chi in chis:
                v = v0 + chi * ((ke + s * (v0 - ke)) / sq - v0)
                Z = sq * v - ke
                c = (T + 1) * (Z[0] ** 2 + Z[1] ** 2) / (T + 1 - b)
                lower = (T + 1) / (T + 1 + Rx) * np.maximum((1 - abs(s - 1)) * np.sqrt(c0) - abs(sq - 1) * np.sqrt(P0), 0) ** 2
                out.append((chi, c, c0, lower, 4 * r0 * (1 + P0)))
        return out
    T, RY, c1, Rx, A1 = 1.7, 0.02, 0.05, 0.1, 1.2
    k = np.sqrt(T / (T + 1))
    assert (k + np.sqrt(c1)) ** 2 < (1 - Rx) * A1 and k - np.sqrt(c1) > np.sqrt(c1 / 2 + RY)
    assert c1 >= 2.4 * RY and Rx ** 2 * A1 <= RY
    for chi, c, c0, lower, four_r in sweep(T, RY, c1, Rx, A1, (0.0, 0.5, 1.0)):
        assert np.all(lower <= np.abs(c) * (1 + 1e-12))
        if chi == 1.0:
            assert np.max(np.abs(c - c0) / c0) < 1e-12
        assert np.max(four_r / np.abs(c)) <= 1
        assert np.min(np.real(c) / np.abs(c)) >= 0.6
    # lambda-chart: b = q lam, P = 1/q >= A1
    q = np.geomspace(1e-8, 1 / A1, 300)
    for lam in 0.1 * np.exp(1j * np.linspace(0, 2 * np.pi, 48, endpoint=False)):
        Q, TH = np.meshgrid(q, np.linspace(0, np.pi, 181), indexing="ij")
        c = tc.quarter_complex_c(Q * lam, 1 / Q, TH, T)
        sharp = (T + 1) / (T + 1 + Rx) * (np.sqrt((1 - Rx) / Q) - k) ** 2
        assert np.all(sharp <= np.abs(c) * (1 + 1e-12))
    # control
    RYc, c1c, A1c = 1e-4, 2.5e-4, 1.0
    kc = np.sqrt(T / (T + 1))
    assert (kc + np.sqrt(c1c)) ** 2 < (1 - Rx) * A1c and Rx ** 2 * A1c > RYc
    worst = max(np.max(four_r / np.abs(c)) for chi, c, c0, lower, four_r in sweep(T, RYc, c1c, Rx, A1c, (0.0,)))
    assert worst > 1
