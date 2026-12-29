"""The normalisation from the contour functional to Gamma_cusp (docs/NORMALISATION.md).

Criteria fixed before the run: the one-loop box's double pole is 4; the derivation gives Gamma^(1) = 4 without
using it; -(4/L) M reproduces the known coefficients through three loops while the rules -4 L M and -4 M fail at
two loops; arXiv:2112.06956 eq. (2.10) as printed gives Gamma^(1) = 1; the measure of CUSP_LOCAL_MODEL section 11
is twice d^D x0. The registered extrapolation of the double pole failed (wrong Richardson formula; kept); the
Neville extrapolation here is the post hoc N1b. Also post hoc (labelled): arXiv:2605.28926 (6.6) read with its
misprinted (2.30) gives the opposite signs (N6); arXiv:2112.06956's resummed trees (1.11)-(1.12) satisfy
g d/dg Gamma = -8 I[F] exactly, its strong-coupling (2.9) has circle mean +g/4, and its ladder (1.14) needs
4/pi^2 (N7).
"""
import mpmath as mp
import pytest

from geocusp import benchmark as bm
from geocusp import cusp_local as cl
from geocusp import lorentzian_edges as le

KNOWN = {1: mp.mpf(4), 2: -4 * mp.pi ** 2 / 3, 3: 44 * mp.pi ** 4 / 45}


def _means():
    return {1: bm.circle_mean_mp(bm.Fbar0, dps=30), 2: bm.circle_mean_mp(bm.Fbar1, dps=30),
            3: bm.circle_mean_mp(bm.Fbar2, dps=30)}


def test_box_double_pole_is_four():
    """N_eta(0) extrapolated to eta = 0 through six values (Neville): the one-loop box's double pole."""
    with mp.workdps(30):
        hs = [mp.mpf("0.004") / 2 ** k for k in range(6)]
        P = [le.box_continued(0, h) for h in hs]
        for m in range(1, len(hs)):
            P = [(-hs[i + m] * P[i] + hs[i] * P[i + 1]) / (hs[i] - hs[i + m]) for i in range(len(P) - 1)]
        assert abs(P[0] - 4) < 1e-12


def test_one_loop_from_the_definitions():
    """-Gamma^(1)/eps^2 = Fbar^(0) * (box double pole)/eps^2, with Fbar^(0) = -1 and the box's 4."""
    fbar0, box = bm.Fbar0(0.3 + 0.1j), 4
    assert fbar0 == -1
    assert -fbar0 * box == 4


def test_rule_and_its_dependence_on_L():
    M = _means()
    rule = {L: -4 * M[L] / L for L in M}
    for L in M:
        assert abs(rule[L] - KNOWN[L]) < 1e-12 * max(1, abs(KNOWN[L]))
        assert abs(bm.cusp_coefficient_from_mean(L, complex(M[L])) - complex(KNOWN[L])) < 1e-9 * max(1, abs(KNOWN[L]))
    assert abs(-4 * 2 * M[2] - KNOWN[2]) > 1          # -4 L M fails at two loops
    assert abs(-4 * M[2] - KNOWN[2]) > 1              # -4 M fails at two loops


def test_printed_constants():
    M = _means()
    # arXiv:2112.06956 (2.10) as printed: g d/dg Gamma = -2 I[F]  =>  Gamma^(L) = -M_L/L
    assert abs(-M[1] / 1 - 1) < 1e-20
    # arXiv:2605.28926 (6.6) read with its misprinted (2.30), calF^(L-1) = Fbar^(L-1): (4/L) M  (N6, post hoc);
    # with its convention calF = -F/g^2 ((4.17)) it gives the known values
    printed = {L: 4 * M[L] / L for L in (1, 2)}
    assert abs(printed[1] + 4) < 1e-20 and abs(printed[2] + KNOWN[2]) < 1e-12
    own = {L: 4 * (-M[L]) / L for L in (1, 2)}
    assert abs(own[1] - 4) < 1e-20 and abs(own[2] - KNOWN[2]) < 1e-12


@pytest.mark.parametrize("p", [0.2, -0.3])
def test_section_11_measure_is_twice_dDx0(p):
    eta = 0.1
    two = complex(cl.box_from_two_edges(p, eta, 1.0))
    plain = -1j * complex(mp.pi ** (2 + eta)) * complex(le.box_continued(p, eta, modulus=1.0)) / eta ** 2
    assert abs(two / plain - 2) < 1e-10


def _circle_mean(f):
    return mp.quad(f, [-mp.pi, 0, mp.pi]) / (2 * mp.pi)


@pytest.mark.parametrize("g", ["0.05", "0.4"])
def test_aht_resummed_trees_satisfy_minus_eight(g):
    """N7 (post hoc): arXiv:2112.06956 (1.11)-(1.12) satisfy g d/dg Gamma_tree = -8 I[F_tree]."""
    with mp.workdps(30):
        g = mp.mpf(g)
        A_of = lambda gg: mp.findroot(lambda A: A - 2 * gg * mp.cos(mp.pi * A / 2), 2 * gg)
        Gam = lambda gg: A_of(gg) * (4 / mp.pi * mp.tan(mp.pi * A_of(gg) / 2) - A_of(gg))
        A = A_of(g)
        I = _circle_mean(lambda phi: -A ** 2 * mp.expj(A * phi) / (mp.expj(A * phi) + 1) ** 2)
        assert abs(g * mp.diff(Gam, g) + 8 * I) < mp.mpf(10) ** -20


def test_aht_strong_coupling_and_ladder():
    """N7 (post hoc): the circle mean of (2.9) is +g/4 (so -8 gives -2g against (1.2)'s +2g); with
    F = -g^2 x (1.13) the relation -8 I needs the prefactor 4/pi^2 in (1.14), not the printed 4/pi."""
    with mp.workdps(30):
        m = _circle_mean(lambda phi: mp.expj(phi) * (2 * (1 - mp.expj(phi)) + (mp.expj(phi) + 1) * 1j * phi)
                         / (mp.expj(phi) - 1) ** 3)
        assert abs(m - mp.mpf(1) / 4) < mp.mpf(10) ** -15      # 0/0 at phi = 0 costs digits: 1.2e-19 at 30 digits
        g = mp.mpf("0.3"); a = mp.sqrt(2) * g
        I = _circle_mean(lambda phi: -g ** 2 * mp.cosh(a * phi) / mp.cosh(a * mp.pi))   # z^{ia} = e^{-a phi}
        dG = lambda c: g * mp.diff(lambda gg: c * mp.log(mp.cosh(mp.sqrt(2) * mp.pi * gg)), g)
        assert abs(dG(4 / mp.pi ** 2) + 8 * I) < mp.mpf(10) ** -20
        assert abs(dG(4 / mp.pi) / (-8 * I) - mp.pi) < mp.mpf(10) ** -20
