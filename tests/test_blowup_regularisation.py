"""The regularising cycle through the real oriented blow-up, in two examples (GATE_6_GLOBAL section 7,
Proposition RB; run 38).

Criteria fixed before run 38 (CRITERIA in the module docstring):
- 1D Beta: the recipe's chain (beta from the cellular boundary with transport factors, pushed in by eps) has period
  Gamma(a)Gamma(b)/Gamma(a+b) to 1e-9, at three points with negative exponents and two eps; at a = 1 (trivial
  monodromy) d(beta) = b has no solution;
- 2D relative: the relative twisted homology of the boundary skeleton vanishes in every degree at three points, and
  at a = 1 it does not.
The relative period check (rb2b, about 40 minutes) is run by ``python -m geocusp.blowup_regularisation rb2b``."""
import mpmath as mp
import pytest

from geocusp import blowup_regularisation as br


@pytest.mark.parametrize("a,b", [(-0.3, -0.6), (-1.7, 0.4), (0.25, -2.35)])
@pytest.mark.parametrize("eps", [0.1, 0.05])
def test_beta_period_of_the_pushed_chain_is_the_continued_beta_function(a, b, eps):
    per, exact, res = br.rb1(mp.mpf(a), mp.mpf(b), mp.mpf(eps))
    assert res < 1e-12
    assert abs(per - exact) / abs(exact) < 1e-9


def test_beta_negative_control_trivial_monodromy_has_no_solution():
    assert br.rb1(mp.mpf(1), mp.mpf(-0.6), mp.mpf(0.1), solve_only=True) > 1e-3


@pytest.mark.parametrize("a,b", [(-0.3, -0.6), (-1.4, 0.35), (0.4, -1.65)])
def test_relative_boundary_homology_vanishes_when_non_resonant(a, b):
    h, _, _ = br.rb2a(mp.mpf(a), mp.mpf(b))
    assert h == (0, 0, 0)


def test_relative_boundary_homology_detects_resonance():
    h, _, _ = br.rb2a(mp.mpf(1), mp.mpf(-0.6))
    assert h == (0, 1, 1)
