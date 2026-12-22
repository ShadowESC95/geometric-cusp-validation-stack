"""docs/PHYSICAL_SCALE.md (run 29, criteria fixed before it): how the dimensionless results become physical."""
import math

import mpmath as mp
import sympy as sp

from geocusp import benchmark
from geocusp import physical_scale as ps


def test_qcd_cusp_top_weight_is_the_n4_coefficients():
    """P1 (can fail on a mistranscribed pi^2 or pi^4 term): the parts of highest transcendental weight of the
    QCD gluon cusp, in g^2 = N alpha_s/(4 pi), are the known N=4 coefficients 4, -4 pi^2/3, 44 pi^4/45 exactly."""
    ref = benchmark.weak_coefficients()
    exact = {1: sp.Integer(4), 2: -4 * sp.pi**2 / 3, 3: 44 * sp.pi**4 / 45}
    for L in (1, 2, 3):
        hw = ps.highest_weight_in_g(L)
        assert sp.simplify(hw - exact[L]) == 0
        assert abs(float(hw) - ref[L]) < 1e-12 * max(1.0, abs(ref[L]))


def test_qcd_cusp_numbers_and_casimir_scaling():
    """P2 (can fail on any lower-weight term): quarks in SU(3), n_f = 5: (5.333, 36.84, 239.2). P3 (holds by
    construction of the formula as transcribed): C_R enters as an overall factor."""
    g = [float(x) for x in ps.qcd_cusp(CR=sp.Rational(4, 3), CA=3, TF=sp.Rational(1, 2), nf=5, CF=sp.Rational(4, 3))]
    assert [round(g[0], 3), round(g[1], 2), round(g[2], 1)] == [5.333, 36.84, 239.2]
    CF, CA = sp.symbols("C_F C_A")
    for q, gl in zip(ps.qcd_cusp(CR=CF), ps.qcd_cusp(CR=CA)):
        assert sp.simplify(q / gl - CF / CA) == 0


def test_electroweak_sudakov_example():
    """P4: C^ew of a lepton doublet, (B.10) against (B.16) of Denner-Pozzorini, and the module's value.
    P5 (normalisation guard, holds by construction): sudakov_exponent uses -(Gamma_0/4)(a/4pi), half the
    textbook double pole -(Gamma_0/2)(a/4pi) entered here by hand. E: the example of the document."""
    s2 = sp.symbols("s2", positive=True)
    c2 = 1 - s2
    assert sp.simplify(sp.Rational(1, 4) / c2 + sp.Rational(3, 4) / s2 - (1 + 2 * c2) / (4 * s2 * c2)) == 0
    for s in (0.22356, ps.SIN2_THETA_W):
        assert abs(ps.ew_casimir_lepton_doublet(s) - (1 + 2 * (1 - s)) / (4 * s * (1 - s))) < 1e-14
    a, C = 0.01, 1.0
    double_pole = -(4.0 / 2) * C * a / (4 * math.pi)
    L = math.log(1e4)
    assert abs(ps.sudakov_exponent(1e2, 1.0, a, C) / L**2 - double_pole / 2) < 1e-15
    rows = ps.ew_example()
    assert [round(100 * (1 - f), 1) for _, _, f in rows] == [1.1, 5.5, 11.0]


def test_triangle_log_squared_is_half_the_double_pole():
    """P5' (can fail; registered after review 22, before the run): the scalar triangle with one massive exchange.
    (a) the simplex quadrature equals pi^2/6 - Li2(1 - 1/m) to 1e-8 relative; (b) its ln^2(1/m) coefficient is 1/2
    within 1e-6 and its ln coefficient 0 within 1e-6. The constant pi^2/3 failed its registered 1e-6 tolerance
    (remainder O(m ln^2 m) at m = 1e-8) and is not asserted here."""
    for m in ("1e-2", "1e-4", "1e-6"):
        quad, closed = ps.triangle_massive_exchange(m), ps.triangle_closed_form(m)
        assert abs(quad / closed - 1) < 1e-8
    with mp.workdps(30):
        ms = [mp.mpf(10) ** -k for k in (8, 10, 12)]
        A = mp.matrix([[mp.log(1 / m) ** 2, mp.log(1 / m), 1] for m in ms])
        B = mp.matrix([ps.triangle_closed_form(m) for m in ms])
        a, b, c = mp.lu_solve(A, B)
        assert abs(a - mp.mpf(1) / 2) < 1e-6
        assert abs(b) < 1e-6
