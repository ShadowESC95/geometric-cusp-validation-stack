"""A uniform mass as the regulator for the weight z^p: the massive box against the expansion from the Mellin-Barnes
integral in the mass (the remainder must be O(M^2 L^2); the bound 50 was fixed before the first run)."""
import numpy as np
import pytest

from geocusp import coulomb as cb


def test_leading_coefficient_is_half_the_double_pole():
    c0 = cb.box_taylor(0.2, 1.0928077571488455, 2.9071922428511545)[0]
    assert abs(c0 - 4 * np.sin(0.2 * np.pi) / (0.2 * np.pi)) < 1e-12


def test_p_zero_limit_is_the_known_one_loop_result():
    S, T, M2 = 1.0928077571488455, 2.9071922428511545, 1e-5
    known = 2 * np.log(M2 / S) * np.log(M2 / T) - np.pi ** 2
    assert abs(cb.leading_expansion(1e-6, M2, S, T) - known) < 1e-4


@pytest.mark.parametrize("p", [0.2, 0.25 + 0.15j])
def test_massive_box_against_the_expansion(p):
    r = cb.regulator_exchange(p, 1e-5, n=60)
    assert r["converged"] and r["ratio"] <= 50, r
