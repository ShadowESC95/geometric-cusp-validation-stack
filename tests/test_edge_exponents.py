"""Lemma E1 (NORMALISATION section 7): the double pole with four different edge exponents."""
import mpmath as mp
import pytest

from geocusp import edge_exponents as ee


@pytest.mark.parametrize("p, shifts", [("0.3", (-0.5, 0.2, -0.1, -0.3)), ("-0.45", (-1, 0, -2, 0.3)), ("0.85", (0.1, -0.33, 0.21, -0.7))])
def test_leading_term_and_rate(p, shifts):
    with mp.workdps(20):
        deviation = []
        for k in ("1e-3", "1e-4"):
            k = mp.mpf(k)
            a = [mp.mpf(str(x)) * k for x in shifts]
            deviation.append(abs(ee.box(mp.mpf(p), a, k) / ee.leading_term(mp.mpf(p), a, k) - 1))
        assert deviation[1] < 1e-3
        assert 8 < deviation[0] / deviation[1] < 12                  # the correction is of first order in eta


def test_equal_exponents_give_the_loop_factor():
    k = mp.mpf("1e-5")
    for loops in (1, 2, 3):
        assert abs(ee.leading_term(0, [-(loops - 1) * k / 2] * 4, k) * k ** 2 * loops ** 2 - 4) < 1e-9


def test_one_wrong_exponent_is_seen():
    with mp.workdps(20):
        k = mp.mpf("1e-4")
        a = [mp.mpf(str(x)) * k for x in (-0.5, 0.2, -0.1, -0.3)]
        e = ee.edge_exponents(a, k)
        wrong = [k] + e[1:]
        prediction = mp.sinpi("0.3") / (mp.pi * mp.mpf("0.3")) * sum(1 / (wrong[i - 1] * wrong[i]) for i in range(4))
        assert abs(ee.box(mp.mpf("0.3"), a, k) / prediction - 1) > 0.05


def test_two_loop_limit_goes_to_the_two_loop_weight():
    """g_eta(z) -> log(z)^2 + pi^2, and the correction is of first order in eta."""
    with mp.workdps(15):
        for z in (0.37, 2.76):
            weight = mp.log(z) ** 2 + mp.pi ** 2
            error = [ee.two_loop_limit(z, eta) - weight for eta in (1e-3, 1e-5)]
            assert abs(error[1]) < 1e-3
            assert 60 < abs(error[0] / error[1]) < 160


def test_two_loop_limit_against_the_feynman_integral():
    """The limit of the exact formula, with three Feynman parameters integrated in closed form, at s = 1.7."""
    with mp.workdps(15):
        z, eta, s = mp.mpf("0.37"), mp.mpf("0.3"), mp.mpf("1.7")
        inner = lambda b: mp.quad(lambda q: (q + b * z / s) ** (eta - 1) / (1 + s * q), [0, 1, mp.inf])
        outer = mp.quad(lambda b: (1 + b) ** (-1 - 2 * eta) * inner(b), [0, 1e-6, 1e-3, 0.1, 1, 10, mp.inf])
        direct = mp.gamma(3 - eta) * 2 * (1 + z) / (2 - eta) / (1 - eta) * outer * s ** eta
        assert abs(ee.two_loop_limit(z, eta) / direct - 1) < 1e-7


def test_guards():
    with pytest.raises(ValueError):
        ee.edge_exponents((0, 0, 0), 0.1)
    with pytest.raises(ValueError):
        ee.leading_term(0.2, (0.1, 0.1, 0, 0), 0.1)
