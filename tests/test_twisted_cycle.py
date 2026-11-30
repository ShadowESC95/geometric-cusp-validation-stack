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


def test_report_and_argument_checks():
    out = tc.report(etas=(0.1,), R=0.4)
    assert all(out["identities"].values()) and abs(out["circle_mean"] - 2 * pi ** 2 / 3) < 1e-12
    assert out["rows"][0]["difference"] < 1e-6
    for bad in (dict(eta=0.0), dict(eta=1.2), dict(R=1.0), dict(R=0.0)):
        with pytest.raises(ValueError):
            tc.decomposition(lambda L: L, **{"eta": 0.3, "R": 0.5, **bad})
