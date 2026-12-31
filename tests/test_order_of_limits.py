"""The limit eta -> 0 on the line Re p = 0 (GATE_6_CHAIN, Proposition OL): consequences for integrals.

The bound on the remainder is proved there. These tests compare the edge piece, from its one-dimensional
formula, with the three corner tori, and can fail: each control has a predicted size. They see the double
pole to 3 per cent and the settling of eta times the remainder, for the first edge piece; not the bound C/eta.
"""
import math

import numpy as np
import pytest
from scipy.special import beta, gamma

from geocusp import cusp_local as cl
from geocusp import twisted_cycle as tc


def test_the_fibre_constant_cancels_the_pole_of_the_beta_function():
    eta = np.linspace(1e-6, 0.5, 2001)
    c = np.pi ** eta * beta(0.5, eta) / gamma(eta)
    assert np.allclose(c, np.pi ** (eta + 0.5) / gamma(eta + 0.5), rtol=1e-12)
    assert c.min() >= 1 and c.max() <= math.pi * (1 + 1e-12)
    assert beta(0.5, 1e-6) > 1e5                                  # without the constant the factor diverges


def test_the_one_dimensional_formula_is_analytic_in_the_power():
    centre, radius, n, eta, rho = 0.3j, 0.2, 16, 0.2, 1.7 / 2.7
    value = complex(cl.edge_piece_one_dim(centre, eta, rho))
    ring = [complex(cl.edge_piece_one_dim(centre + radius * np.exp(2j * np.pi * k / n), eta, rho)) for k in range(n)]
    assert abs(np.mean(ring) - value) < 1e-10 * abs(value)        # the mean value property
    assert abs(np.mean(np.abs(ring)) - abs(value)) > 1e-6 * abs(value)      # a non-analytic function has no such property
    assert complex(cl.edge_piece_one_dim(0.2 + 0j, eta, rho)) == pytest.approx(complex(cl.edge_piece_one_dim(0.2, eta, rho)), rel=1e-14)


@pytest.mark.parametrize("p, T", [(0.3j, 1.7), (0.0, 0.6)])
def test_the_corners_carry_the_double_pole_without_a_continuation_in_p(p, T):
    r = {eta: tc.edge_piece_against_corners(p, eta, T, one_dimensional=True, n=6) for eta in (0.02, 0.01)}

    def limit(g):                                                 # linear extrapolation to eta = 0
        return 2 * g(0.01) - g(0.02)

    lead = limit(lambda e: e ** 2 * r[e]["edge_piece"])
    share = lambda wrong: limit(lambda e: e ** 2 * (r[e]["remainder"] + wrong(e))) / lead
    ratio = lambda e: (np.exp(4j * np.pi * e) - 1) / (np.exp(2j * np.pi * e) - 1)
    assert abs(share(lambda e: 0)) < 0.03
    settled = r[0.01]["eta_times_remainder"] / r[0.02]["eta_times_remainder"]
    assert abs(settled - 1) < 0.05                                # a wrong corner by 5 per cent gives 0.07 to 0.19
    assert abs(share(lambda e: r[e]["far"][1]) - 0.25) < 0.03     # one far corner left out
    assert abs(share(lambda e: r[e]["near"]) - 0.5) < 0.03        # the near end left out
    assert abs(share(lambda e: (1 - ratio(e)) * sum(r[e]["far"])) + 0.5) < 0.03       # c_eta c_eta at the far corners
