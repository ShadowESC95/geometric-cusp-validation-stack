"""The single pole of an edge piece and of the regulated integral.

CUSP_LOCAL_MODEL section 11.5 (corollary), GATE_6_BOUNDS Corollary M', GATE_6_GLOBAL section 7
(Proposition R).
"""
from math import pi

import mpmath as mp
import numpy as np
import pytest

from geocusp import contour_integral as ci
from geocusp import cusp_local as cl
from geocusp import lorentzian_edges as le
from geocusp import twisted_cycle as tc


@pytest.mark.parametrize("p, rho, side", [(-0.3, 1.7 / 2.7, 0), (0.2, 2.4, 0), (0.2, -1.2, 1), (0.2, -1.2, -1)])
def test_edge_piece_minus_its_singular_part_is_bounded(p, rho, side):
    """A(p; rho) minus -2 i pi^(2+eta) B(eta, eta) Gamma(1-p-eta)/(eta Gamma(1-p)^2 Gamma(1+p)) stays
    bounded as eta -> 0, for spacelike diagonals (0 < rho < 1) and for a timelike one (rho > 1, rho < 0)."""
    old = mp.mp.dps
    mp.mp.dps = 18
    try:
        rest = []
        for eta in ("0.02", "0.01", "0.005"):
            A = cl.edge_piece_one_dim(mp.mpf(p), mp.mpf(eta), mp.mpf(rho), side=side, dps=18)
            rest.append(A - cl.edge_piece_singular_part(p, eta))
        assert abs(A) > 1e5 and all(abs(r) < 100 for r in rest)
        assert abs(rest[2] - rest[1]) < abs(rest[1] - rest[0]) < 0.03 * abs(rest[0])     # it converges
    finally:
        mp.mp.dps = old


def test_single_pole_coefficient_of_an_edge_piece():
    """The coefficient of 1/eta in A/kappa_eta is 4 i sin(pi p)(psi(1) - psi(1-p))/p, whatever T is:
    the double and single poles are those of (2/eta^2) times the regulated circle functional."""
    old = mp.mp.dps
    mp.mp.dps = 22
    try:
        for p, T in ((mp.mpf("-0.3"), mp.mpf("1.7")), (mp.mpf("0.2"), mp.mpf("0.6"))):
            double = 4j * mp.sin(mp.pi * p) / p
            steps = [mp.mpf("0.04") / 2 ** k for k in range(5)]
            g = [((cl.edge_piece_one_dim(p, h, T / (T + 1), dps=22) / (-mp.pi ** (1 + h) / mp.gamma(1 + h))) - double / h ** 2) * h
                 for h in steps]
            for level in range(1, len(g)):
                g = [(2 ** level * g[i + 1] - g[i]) / (2 ** level - 1) for i in range(len(g) - 1)]
            closed = 4j * mp.sin(mp.pi * p) * (mp.digamma(1) - mp.digamma(1 - p)) / p
            assert abs(g[0] - closed) < 1e-7 * abs(closed)
            # the same from the circle functional: 2 d/d eta of L_eta at eta = 0
            h = 1e-5
            slope = (tc.loop_functional(float(p), h) - tc.loop_functional(float(p), -h)) / (2 * h)
            assert abs(2 * slope - complex(closed)) < 1e-7 * abs(closed)
            assert abs(2 * tc.loop_functional(float(p), 0.0) - complex(double)) < 1e-12
    finally:
        mp.mp.dps = old


def test_box_through_first_order():
    """Corollary M': the Mellin-Barnes function is its residue term up to O(eta^3) and the sum of the
    two edge pieces up to O(eta^2), also for complex p and with a timelike diagonal."""
    old = mp.mp.dps
    mp.mp.dps = 20
    try:
        for p, x, theta in ((mp.mpf("-0.3"), 1 / mp.mpf("1.7"), 0), (mp.mpf("0.1") + 0.4j, mp.mpf("2.5"), 0),
                            (mp.mpf("0.2"), mp.mpf("2.5"), mp.pi)):
            third, second = [], []
            for eta in (mp.mpf("0.02"), mp.mpf("0.01")):
                N = le.regulated_double_pole_complex(p, eta, x, theta)
                third.append((N - le.box_residue_form(p, eta, x, theta)) / eta ** 3)
                second.append((N - le.box_two_edge_pieces(p, eta, x, theta)) / eta ** 2)
            assert abs(third[1]) < 30 and abs(third[1] - third[0]) < 0.05 * abs(third[1])
            assert abs(second[1]) < 30 and abs(second[1] - second[0]) < 0.05 * abs(second[1])
        # both timelike regions: log(s/t) is log|s/t| + i pi; for t > 0 with the factor e^(i pi eta)
        p, x = mp.mpf("0.2"), mp.mpf("2.5")
        M = mp.sin(mp.pi * p) / (mp.pi * p)
        for theta, phase in ((mp.pi, 0), (-mp.pi, 1)):
            quotient = []
            for eta in (mp.mpf("0.02"), mp.mpf("0.01")):
                N = le.box_continued(p, eta, x, theta) * mp.exp(1j * mp.pi * eta * phase)
                first = M * (4 + 2 * eta * (mp.log(x) + 1j * mp.pi - mp.digamma(1 + p) - mp.digamma(1 - p)))
                quotient.append((N - first) / eta ** 2)
            assert abs(quotient[1]) < 30 and abs(quotient[1] - quotient[0]) < 0.05 * abs(quotient[1])
    finally:
        mp.mp.dps = old


def test_first_order_for_a_benchmark_weight():
    """eps^2 s t I_eta[F] = 4 M[F] + 2 eta ((log(s/t) + 2 gamma) M[F] + M_log[F]) + O(eta^2) for
    F = log^2 z + pi^2, with M_log the mean of F log(2 + 2 cos phi) over the unit circle."""
    logs = (pi ** 2, 0.0, 1.0)
    old = mp.mp.dps
    mp.mp.dps = 20
    try:
        f = lambda phi: sum(c * (1j * phi) ** k for k, c in enumerate(logs))
        M = mp.quad(f, [-mp.pi, mp.pi]) / (2 * mp.pi)
        M_log = mp.quad(lambda u: (f(mp.pi - u) + f(u - mp.pi)) * 2 * mp.log(2 * mp.sin(u / 2)), [0, mp.pi]) / (2 * mp.pi)
        assert abs(M - 2 * mp.pi ** 2 / 3) < 1e-15 and abs(M_log - mp.mpf("4.80822761264")) < 1e-9
        for x in (0.376, 2.5):
            quotient = [complex((ci.exact_value(eta, x, logs=logs) - (4 * M + 2 * eta * ((mp.log(x) + 2 * mp.euler) * M + M_log))) / eta ** 2)
                        for eta in (0.02, 0.01)]
            assert abs(quotient[1]) < 120 and abs(quotient[1] - quotient[0]) < 0.03 * abs(quotient[1])
    finally:
        mp.mp.dps = old


def test_single_pole_of_the_box_found_by_pysecdec():
    """The single poles that pySecDec found for the box (external/pysecdec/README.md, |s| = 1.0928,
    |t| = 2.9072) are those of Corollary M' with the factor |t|^eta: an outside check of the closed form."""
    s, t = mp.mpf("1.0928077571488455"), mp.mpf("2.9071922428511545")
    for p, found in ((mp.mpf(0), 4.6207387769), (mp.mpf(1) / 5, 4.5090331307)):
        M = mp.sin(mp.pi * p) / (mp.pi * p) if p else 1
        closed = M * (4 * mp.log(t) + 2 * (mp.log(s / t) - mp.digamma(1 + p) - mp.digamma(1 - p)))
        assert abs(closed - found) < 2e-10
    timelike = 4 * mp.log(t) + 2 * (mp.log(s / t) + 1j * mp.pi - 2 * mp.digamma(1))
    assert abs(mp.conj(timelike) - (4.6207387783 - 6.2831853081j)) < 5e-9      # t > 0, pySecDec's convention
    assert abs(mp.conj(timelike) - (4.6207387761 - 6.2831853087j)) < 5e-9      # s > 0


@pytest.mark.parametrize("p, T", [(-0.3, 1.7), (-0.6, 0.6)])
def test_single_pole_from_the_faces_of_the_chain(p, T):
    """Proposition R: the faces of the regularised keyhole chain, with the coefficients 1, 1, 1, 1/2,
    reproduce the exact single pole. The prolongation of (1,2) and the edge (2,3) contribute nothing,
    and the edge (3,4) cancels against the divisor over x_3."""
    out = tc.single_pole_from_faces(p, T, radius=min(0.1, 0.9 * T / (4 * (T + 1))))
    assert out["difference"] < 1e-5 * abs(out["exact"])
    assert abs(out["divisor_over_x3"] - out["divisor_exact"]) < 2e-6 * abs(out["divisor_exact"])
    assert abs(out["edge_12"]) < 1e-6 and out["edge_23"] == 0
    assert abs(out["edge_34"] + out["divisor_over_x3"]) < 1e-5 and abs(out["edge_34"] - np.log((T + 1) / T) / abs(p)) < 1e-12
    assert abs(out["double_pole"] - 2 / abs(p)) < 1e-12
    exact = 4j * np.sin(pi * p) * complex(mp.digamma(1) - mp.digamma(1 - p)) / p
    assert abs(out["reduced_form_exact"] - exact) < 1e-10 and abs(out["reduced_form_total"] - exact) < 1e-5 * abs(exact)
    with pytest.raises(ValueError):
        tc.single_pole_from_faces(0.2, T)
    with pytest.raises(ValueError):
        tc.single_pole_from_faces(p, T, radius=0.3)


@pytest.mark.parametrize("chart", ["beta", "rho"])
def test_regions_next_to_the_prolongation_of_the_edge_12(chart):
    """Proposition R, part 1: in each of the two regions the integral over the radial coordinate
    equals the circle integral over e^(2 pi i eta) - 1, so the fibre integral is holomorphic on the disc."""
    out = tc.edge_12_region(-0.3, 0.3, 1.7, chart)
    assert out["difference"] < 1e-11 * abs(out["segment"]) and abs(out["segment"]) > 1
    other = tc.edge_12_region(-0.3, 0.3, 1.7, chart, R=0.03)
    assert abs(other["segment"]) < abs(out["segment"]) and other["difference"] < 1e-11 * abs(other["segment"])
    with pytest.raises(ValueError):
        tc.edge_12_region(0.8, 0.3, 1.7, chart)                              # beyond 1 - eta
    with pytest.raises(ValueError):
        tc.edge_12_region(0.2, 0.3, 1.7, chart, keep_circle=False)          # p > 0 keeps the circle


def test_keyhole_bracket_against_a_closed_form():
    """Proposition R': for g = u^(-1-p)/(1+u)^2 the bracket is the continuation of the lip integral,
    Gamma(-p) Gamma(2+p), for p of either sign and complex, and does not depend on the radius."""
    from scipy.special import gamma

    for p in (0.2, 0.45, -0.4, 0.3 + 0.5j):
        values = []
        for radius in (0.3, 0.01):
            u, w, logs = tc.keyhole_bracket_rule(radius, p, 24)
            values.append(np.sum(w * np.exp((-1 - p) * logs) / (1 + u) ** 2))
        assert abs(values[0] / (gamma(-p) * gamma(2 + p)) - 1) < 1e-6 and abs(values[0] - values[1]) < 1e-12
    with pytest.raises(ValueError):
        tc.keyhole_bracket_rule(0.1, 1.0)


def test_regions_next_to_the_prolongation_with_the_circle_kept():
    """Proposition R': with the circle of the keyhole kept, the region integrals for p < 0 equal those
    over the lip; for p > 0, where the circle cannot be shrunk, Lemma T2 still holds and the value
    does not depend on the radius of the circle (dropping the circle would make it depend). Both
    charts; the values are converged to better than 1e-6 at n = 12."""
    for chart in ("rho", "beta"):
        lips = tc.edge_12_region(-0.3, 0.3, 1.7, chart, n=12)
        kept = tc.edge_12_region(-0.3, 0.3, 1.7, chart, n=12, keep_circle=True)
        assert abs(kept["segment"] - lips["segment"]) < 1e-9 * abs(lips["segment"])
        a = tc.edge_12_region(0.2, 0.3, 1.7, chart, n=12)
        b = tc.edge_12_region(0.2, 0.3, 1.7, chart, n=12, radius=0.004)
        assert a["difference"] < 1e-12 * abs(a["segment"]) and abs(a["segment"]) > 1
        assert abs(a["segment"] - b["segment"]) < 1e-12 * abs(a["segment"])
    assert abs(a["segment"] + 7.6744) < 1e-3                                # beta chart, p = 0.2
    with pytest.raises(ValueError):
        tc.edge_12_region(0.2, 0.3, 1.7, "rho", radius=0.02)                # the circle must stay within tube/4


@pytest.mark.parametrize("p", [0.2, 0.45])
def test_graded_rule_next_to_the_prolongation_converges_where_the_earlier_one_does_not(p):
    """Run 48: in the rho chart the integrand has a power-law end at beta/rho = 0. The graded rule converges
    exponentially there; the earlier rule, kept as rule="smoothstep", is still off by more than 1e-7 at n = 16."""
    fine = tc.edge_12_region(p, 0.3, 1.7, "rho", n=16)
    coarse = tc.edge_12_region(p, 0.3, 1.7, "rho", n=12)
    earlier = tc.edge_12_region(p, 0.3, 1.7, "rho", n=16, rule="smoothstep")
    size = abs(fine["segment"])
    assert fine["rule"] == "graded" and size > 1
    assert abs(coarse["segment"] - fine["segment"]) < 1e-9 * size
    assert 1e-7 * size < abs(earlier["segment"] - fine["segment"]) < 1e-4 * size
    with pytest.raises(ValueError):
        tc.edge_12_region(p, 0.3, 1.7, "rho", rule="gauss")


def test_end_rules_against_closed_forms():
    """The two node sets behind the graded rule, on t^(a-1) g(t) with a power-law end, where int = B(a, 3) for
    g = (1 - t)^2; the distances of `_towards_end` stay exact far below the rounding of 1 - d."""
    from scipy.special import beta as euler_beta

    for a in (0.3, 0.55, 1.3):
        for t, w in (tc._log_to_zero(1.0, 16, a), tc._towards_end(1.0, 16, a)):
            assert abs(np.sum(w * t ** (a - 1) * (1 - t) ** 2) / euler_beta(a, 3) - 1) < 1e-9
            assert np.all(t > 0) and np.all(t < 1) and t.min() < 1e-14


def test_each_edge_piece_is_one_term_of_the_box():
    """In the units of GATE_6_BOUNDS (s/t = 1/T) the edge piece A(p; T) is the term with (s/t)^eta of
    `box_two_edge_pieces` and T^eta A(-p; 1/T) the other one, each up to O(eta^2); together they are
    the Mellin-Barnes function exactly."""
    old = mp.mp.dps
    mp.mp.dps = 20
    try:
        p, T = mp.mpf("-0.3"), mp.mpf("1.7")
        rest = []
        for eta in (mp.mpf("0.02"), mp.mpf("0.01")):
            c = eta ** 2 / (-2j * mp.pi ** (2 + eta))
            first = c * T ** (-eta) * cl.edge_piece_one_dim(p, eta, T / (T + 1), dps=20)
            second = c * cl.edge_piece_one_dim(-p, eta, 1 / (T + 1), dps=20)
            rest.append(((first - 2 * T ** (-eta) / (mp.gamma(1 + p) * mp.gamma(1 + eta - p))) / eta ** 2,
                         (second - 2 / (mp.gamma(1 - p) * mp.gamma(1 + eta + p))) / eta ** 2))
            assert abs(first + second - le.regulated_double_pole_complex(p, eta, 1 / T)) < 1e-15
        for k in (0, 1):
            assert abs(rest[1][k]) < 10 and abs(rest[1][k] - rest[0][k]) < 0.05 * abs(rest[1][k])
        assert abs(rest[1][0] - rest[1][1]) > 1                              # the two terms are not interchangeable
    finally:
        mp.mp.dps = old


def test_loop_functional_against_its_integral():
    """L_eta[z^p] = i int (1 + e^(-i phi))^eta e^(i p phi) d phi, by quadrature."""
    for p, eta in ((0.2, 0.3), (-0.45, 0.1), (0.0, 0.25)):
        value = 1j * mp.quad(lambda phi: (1 + mp.exp(-1j * phi)) ** eta * mp.exp(1j * p * phi), [-mp.pi, 0, mp.pi])
        assert abs(complex(value) - tc.loop_functional(p, eta)) < 1e-12


def test_integrand_next_to_the_prolongation_of_the_edge_12_is_that_of_J():
    """The integrand of `edge_12_region` is the integrand of J after the change of variables
    y = (u3 + nu)/(1 - beta), x = u3/(u3 + nu): this catches a wrong far propagator or power."""
    p, eta, T = -0.3, 0.3, 1.7
    rng = np.random.default_rng(7)
    for _ in range(200):
        beta, nu, u3, theta = rng.uniform(0.01, 0.6), 10 ** rng.uniform(-2, 1), 10 ** rng.uniform(-2, 1), rng.uniform(0, pi)
        y, x = (u3 + nu) / (1 - beta), u3 / (u3 + nu)
        r = tc.far_propagator_ratio(beta, y, x, theta, T)
        j = (beta ** (eta - 1) * (1 - beta) ** (eta - p) * y ** (eta - 1) * (1 + y) ** (-1 - p)
             * (1 - x) ** eta * x ** (-1 - p) * r ** (p - 1))
        expected = j / ((1 - beta) * (u3 + nu)) / (beta ** (eta - 1) * nu ** eta)
        assert abs(tc._edge_12_integrand(beta, nu, u3, theta, p, T) - expected) < 1e-12 * abs(expected)


def test_divisor_over_x3_closed_form():
    """Proposition R: the regulated integral over the divisor over x_3 has the closed form of its proof,
    and the finite part of each half is -log((T+1)/T)/|p|. About two minutes."""
    out = tc.divisor_over_x3(-0.3, 1.7, 0.3, 0.2)
    assert out["relative_difference"] < 1e-8
    assert abs(out["finite_part_of_each_half"] + np.log(2.7 / 1.7) / 0.3) < 1e-14
    small = tc.divisor_over_x3(-0.3, 1.7, 1e-4, 2e-4, quadrature=False)["closed_form"]
    assert abs(small - (1 / 1e-4 + 1 / 2e-4) * (2.7 / 1.7) ** -1e-4 / 0.3) < 1e-6 * small
    with pytest.raises(ValueError):
        tc.divisor_over_x3(0.2, 1.7, 0.1, 0.1)


def test_solver_single_pole():
    from geocusp import solver

    out = solver.single_pole(-0.3, 1.7, 0.01)
    assert abs(out["edge_piece"]["difference"][1] - 46.511) < 0.01
    assert abs(out["regulated_integral"]["minus_residue_form_over_eta_cubed"][0] - 5.50) < 0.02
    assert out["faces_of_the_chain"]["difference"] < 1e-5
    with pytest.raises(ValueError):
        solver.single_pole(0.7, 1.7, 0.01)


def test_charts_next_to_the_cusp_x3_are_exact():
    """Proposition R, part 2: the invariants and Jacobians of the three charts next to x_3."""
    assert all(tc.near_x3_charts().values())


@pytest.mark.parametrize("chart", ["b", "lambda", "alpha"])
def test_regions_next_to_the_cusp_x3(chart):
    """Proposition R, part 2: in each chart the form is radial^(2 eta - 1) times a function holomorphic
    in the radial coordinate, so the segment equals the circle over e^(4 pi i eta) - 1, for p of
    either sign (the circle of the keyhole kept in the b- and lambda-charts)."""
    for p in (-0.3, 0.2, 0.45):
        out = tc.near_x3_region(p, 0.3, 1.7, chart)
        assert out["difference"] < 1e-12 * abs(out["segment"]) and abs(out["segment"]) > 1e-4
    if chart in ("b", "lambda"):                       # the bracket does not depend on the radius of the circle
        small = tc.near_x3_region(0.2, 0.3, 1.7, chart, r0=0.002)
        assert abs(small["segment"] - tc.near_x3_region(0.2, 0.3, 1.7, chart)["segment"]) < 1e-10 * abs(small["segment"])
    if chart == "b":                                   # Lemma M: the end of the lips moves with b
        moving = tc.near_x3_region(0.2, 0.3, 1.7, "b", keep=1.5, moving=True)
        assert moving["difference"] < 1e-12 * abs(moving["segment"])
    with pytest.raises(ValueError):
        tc.near_x3_region(0.8, 0.3, 1.7, chart)


def test_pinch_in_the_timelike_piece_that_does_not_reduce():
    """With s = 1, t = -T, 0 < T < 1 and 0 < beta < T, the zeros of x01^2 (upper half plane) and x03^2
    (lower) have the same real part exactly on rho = beta (1 - beta), at a distance proportional to
    the displacement: a pinch from opposite sides, away from the edges (GATE_6_GLOBAL section 7)."""
    for beta in (0.15, 0.3):
        rho = beta * (1 - beta)
        gaps = []
        for eps in (1e-2, 1e-4, 1e-6):
            zeros, coeff, const = cl.general_alpha_zeros(beta, rho, 0.2, 1.0, -0.45, eps)
            assert zeros["u1"].imag > 0 > zeros["u3"].imag
            gaps.append(abs(zeros["u1"] - zeros["u3"]))
        assert abs(gaps[1] / gaps[0] - 1e-2) < 1e-6 and abs(gaps[2] / gaps[1] - 1e-2) < 1e-6
        away = cl.general_alpha_zeros(beta, 1.3 * rho, 0.2, 1.0, -0.45, 1e-6)[0]
        assert abs(away["u1"] - away["u3"]) > 0.1


@pytest.mark.parametrize("radial", [0.03, 0.03 * np.exp(2.1j)])
def test_charts_next_to_the_cusp_x3_against_the_original_variables(radial):
    """The integrand of each chart of Proposition R, part 2, against the same quantity computed from
    the invariants in (alpha, beta, rho, u3) and the Jacobian, at a real and a complex radial value:
    this catches a wrong propagator, power or weight, which the Lemma T2 checks cannot see. The
    integrands are symmetrised in theta -> pi - theta, as the transverse average is, so the branch of
    sqrt(rho) at complex radial values does not matter."""
    T, p, eta = 1.7, 0.2, 0.3
    c = 2 * np.sqrt(T * (1 + T))
    thetas = (0.7, pi - 0.7)

    def original(alpha, beta, rho, u3, log_k, scale, jac_weight):
        total = 0
        for theta in thetas:
            w = -alpha * beta - rho
            u1 = w - beta
            u4 = -T * (1 - beta) - alpha * (T + beta) - rho + c * np.sqrt(rho) * np.cos(theta)
            zeta_p = np.exp(p * (np.log(-w * u4 / (u1 * T) / scale) - log_k))
            total = total + zeta_p / (w * u1 * u3 * u4) * jac_weight
        return total

    def chart(name, r, f1, f2, log_k=None):
        return sum(tc._x3_integrand(name, r, f1, f2, theta, p, eta, T, log_k) for theta in thetas)

    for K, logK in ((0.4, np.log(0.4)), (0.012 * np.exp(-2.0j), np.log(0.012) - 2.0j)):
        b, P = radial, 0.17                                               # b-chart: u3 = b^2 K
        mine = chart("b", b, P, K, logK)
        theirs = original(b * (K + (1 - b) * P), 1 - b, b * b * (1 - b) * P, b * b * K, logK, b * b,
                          b ** 4 * (1 - b) ** (1 + eta) * P ** eta)
        assert abs(mine - theirs) < 1e-10 * abs(theirs)
        lam, q = radial, 0.4                                              # lambda-chart: u3 = q lam^2 K
        b = q * lam
        mine = chart("lambda", lam, q, K, logK)
        theirs = original(lam * (K + 1 - b), 1 - b, q * lam * lam * (1 - b), K * q * lam * lam, logK, q * lam * lam,
                          lam ** 4 * q ** (1 + eta) * (1 - b) ** (1 + eta))
        assert abs(mine - theirs) < 1e-10 * abs(theirs)
    a, bb, tau = radial, 0.3, 0.2                                         # alpha-chart, lips
    b = bb * a
    u3 = bb * a * a * (1 - tau * (1 - b))
    mine = chart("alpha", a, bb, tau)
    theirs = original(a, 1 - b, tau * bb * a * a * (1 - b), u3, np.log(u3 / (bb * a * a)), bb * a * a,
                      a ** 4 * bb ** (1 + eta) * tau ** eta * (1 - b) ** (1 + eta))
    assert abs(mine - theirs) < 1e-10 * abs(theirs)


def test_region_near_the_edge_34_where_the_tube_crosses_the_keyhole():
    """Proposition R, part 2, next to x_3 near the direction of (3,4): in the coordinates of Proposition T2
    at fixed base the keyhole loop (cut at |Y2| = Y_max and joined there to the lips), the tube boundary
    and the arcs do not depend on b, also where the tube boundary crosses the loop, so Lemma T2 holds
    with the exponent 2 eta. Loops with the same ends give the same fibre integral (Cauchy)."""
    for p in (-0.3, 0.2, 0.45):
        out = tc.near_34_region(p, 0.3, 1.7)
        assert out["contains_crossing"] and out["difference"] < 1e-12 * abs(out["segment"])
    loops = [tc._x34_fibre(0.03, 0.2, 0.3, 1.7, (0.05, 0.06), 0.02, 2.0, centre, 24) for centre in (0.3, 0.1, 0.45)]
    assert max(abs(v - loops[0]) for v in loops) < 1e-10 * abs(loops[0]) and abs(loops[0]) > 0.1
    with pytest.raises(ValueError):
        tc.near_34_region(0.2, 0.3, 1.7, R=0.05, Y_max=20.0)
    with pytest.raises(ValueError):                    # the zero of x02^2 would enter the unit disc of x
        tc.near_34_region(0.2, 0.3, 1.7, c_window=(0.005, 0.3))
    with pytest.raises(ValueError):                    # sqrt(c_b) > 3.4 k: only the square of the condition holds
        tc.near_34_region(-0.3, 0.3, 0.01, c_window=(0.005, 0.3))


@pytest.mark.parametrize("b", [0.02, 0.02 * np.exp(2.3j)])
def test_chart_near_the_edge_34_against_the_original_variables(b):
    """The integrand of the chart near (3,4), per db dc dx, against the same quantity from the invariants
    in (alpha, beta, rho, kappa), with the Jacobian of (alpha, |d|^2) in (x, c); and the tube boundary
    |Y2| = R_Y is |x04^2| = (T+1-b) |b| R_Y. Symmetrised in theta', as the transverse average is."""
    T, p, eta = 1.7, 0.2, 0.3
    k, cc = np.sqrt(T / (T + 1)), 2 * np.sqrt(T * (1 + T))
    for c, x in ((0.03, 0.4 - 0.3j), (0.012, -0.5 + 0.2j), (0.05, 0.9 + 0.05j)):
        mine, theirs = 0, 0
        for theta in (0.8, pi - 0.8):
            mine = mine + tc._x34_integrand(b, c, x, theta, p, eta, T)
            Y = c / (1 - x)
            d2 = b * b * (T + 1 - b) * c / (T + 1)                      # |v - v_*|^2
            d = b * np.sqrt((T + 1 - b) * c / (T + 1))                     # continued analytically in b
            kappa = b * k + d * np.cos(theta)                            # v . e
            rho = b * b * k * k + 2 * b * k * d * np.cos(theta) + d2
            alpha = (-T * b - rho + cc * kappa) / (T + 1 - b) + b * Y
            beta = 1 - b
            w = -alpha * beta - rho
            u1, u3 = w - beta, w + alpha
            u4 = -T * (1 - beta) - alpha * (T + beta) - rho + cc * kappa
            assert abs(u3 - b * b * x * Y) < 1e-12 and abs(u4 + (T + 1 - b) * b * Y) < 1e-12
            jac = (b * c / (1 - x) ** 2) * (b * b * (T + 1 - b) / (T + 1)) * b ** (2 * eta) * ((T + 1 - b) * c / (T + 1)) ** eta
            zeta_p = np.exp(p * (np.log(-1 / x) + np.log(-w * u4 / (u1 * b * b * Y * T))))   # z = (-1/x)(-w u4/(u1 b^2 Y T))
            theirs = theirs + -T * zeta_p / (w * u1 * u3 * u4) * jac / b ** (2 * eta - 1)
        assert abs(mine - theirs) < 1e-9 * abs(theirs)
