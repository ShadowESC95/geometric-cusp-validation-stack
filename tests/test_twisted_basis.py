import sympy as sp

from geocusp import twisted_basis as tb


def test_twisted_cohomology_has_dimension_three():
    """The critical points of log u number 3 (prediction fixed before the first run; it held in all four draws),
    for generic exponents and for those of z^p. This is the signed Euler characteristic. It equals dim H^4 only for
    non-resonant exponents; the count is also 3 at eta = 0, where they are resonant, so this test does not check
    non-resonance."""
    gamma = sp.Rational(178, 291)
    assert tb.critical_point_count(gamma, [sp.Rational(-83, 89), sp.Rational(29, 89), sp.Rational(-27, 89), sp.Rational(76, 89)]) == 3
    p = sp.Rational(-14, 83)
    assert tb.critical_point_count(sp.Rational(-49, 100), [-1 - p, -1 + p, -1 - p, -1 + p]) == 3   # eta = 0.01


def test_double_pole_is_four_M_for_every_power():
    """The double pole of the analytically continued period of z^q w is 4 M[z^q] in the normalisation of q = 0,
    at q = p - 1, p, p + 1 (the first run: q = p - 2 .. p + 2, to 1e-11). Criterion fixed before the run: 1e-6."""
    p = 0.13 + 0.07j
    for k in (-1, 0, 1):
        assert abs(tb.double_pole_ratio(p + k, etas=("4e-3", "2e-3", "1e-3")) - 1) < 1e-6


def test_power_basis_is_independent():
    """z^(p-1) w, z^p w, z^(p+1) w are independent in twisted cohomology. The first run's criterion, the determinant
    over the product of the column norms, failed (6e-8 and 7e-13): the column norms grow like eta^-3, so that ratio
    falls like eta^5 whatever the rank. The second run's criteria, fixed before it: the determinant is the same at
    60 and 30 digits to 1e-20, and is above 1e-20 of the product of the row norms. (That ratio is proportional to
    eta: the frame of local solutions degenerates at eta = 0, which this test does not detect.)"""
    for eta in ("1e-2", "1e-3"):
        rep = tb.power_basis_determinant(eta=eta)
        assert rep["precision_change"] < 1e-20
        assert rep["det_over_rows"] > 1e-20
