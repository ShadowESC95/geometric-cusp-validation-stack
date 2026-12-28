"""Lemma H6′ (a continuous end field for a timelike diagonal) and Lemma C′ (opposite zeros are separated):
GATE_6_GLOBAL section 7, run 39. Each test has a fixed criterion; the present envelope is the negative control."""
import numpy as np
import pytest

from geocusp import feynman_contour as fc
from geocusp.timelike_end_field import TimelikeSquare, continuous_envelope, hyperplane_survey, jump_survey, \
    separation_survey


@pytest.fixture(scope="module")
def sq():
    return TimelikeSquare()


def test_lemma_c_prime_identities_and_no_coincidence_off_the_chords(sq):
    """The three separation identities hold exactly (up to roundoff), and next to the chords (offsets 1e-5 to
    1e-1) every opposite pair with zero 4 is separated: 1 - nu^2 |y|^2 / |y - yc|^2 > 0."""
    r = separation_survey(sq, n=2000, seed=11)
    assert r["max_relative_residual"] < 1e-10
    assert all(v > 0 for v in r["min_relative_separation"].values())


def test_continuous_envelope_is_admissible_strict_and_ordered(sq):
    """Claims 1 and 2 at base points with rho > 0 off the chords: tau_i > 0, sigma_i h_env(s_i) >= -m_i + tau_i,
    and Env_low <= Env_up on a grid along the line."""
    rng = np.random.default_rng(23)
    checked = 0
    for k in range(300):
        if k % 3 == 0:
            x = sq.C.centre + rng.normal(size=4) * rng.choice([0.3, 1.0, 3.0])
        elif k % 3 == 1:
            x = sq.near_chord(rng, -3, -1)
        else:
            b = rng.uniform(0.02, 0.98)
            r = np.sqrt(sq.D * b * (1 - b)) * (1 + 0.05 * rng.uniform(-1, 1))
            th = rng.uniform(0, 2 * np.pi)
            x = sq.X2 + rng.normal() * sq.P1 + b * sq.P2 + r * (np.cos(th) * sq.E1 + np.sin(th) * sq.E2)
        nu, yp, rho, zs = sq.zeros(x)
        if rho <= 0 or nu <= 0:
            continue
        L0, h_env = continuous_envelope(zs, sq.h0, sq.width)
        scale = sq.h0 + max(abs(z["m"]) for z in zs)
        for z in zs:
            assert z["tau"] > 0
            assert z["sigma"] * h_env(z["s"]) >= -z["m"] + z["tau"] - 1e-12 * scale
        lows = [(-z["m"] + z["tau"], z["s"]) for z in zs if z["sigma"] > 0]
        ups = [(z["m"] - z["tau"], z["s"]) for z in zs if z["sigma"] < 0]
        if lows and ups:
            for s in np.linspace(min(z["s"] for z in zs) - 1, max(z["s"] for z in zs) + 1, 41):
                lo = max(l - L0 * abs(s - sv) for l, sv in lows)
                up = min(u + L0 * abs(s - sv) for u, sv in ups)
                assert lo <= up + 1e-12 * scale
        checked += 1
    assert checked >= 250


@pytest.mark.parametrize("plane", ["a12", "a3", "a4"])
def test_continuous_end_field_has_no_jump_at_the_hyperplanes(sq, plane):
    """Claim 3 (run 39's P2): |h(x + e d) - h(x - e d)| at e = 1e-10 is at most 1e-2 times that at 1e-7 plus
    1e-9 h0, at every sampled point of the hyperplane."""
    bh = {"a12": 0.0, "a3": sq.beta_i[2], "a4": sq.beta_i[3]}[plane]
    assert jump_survey(sq, bh, n=40, seed=7)["fails"] == 0


def test_present_envelope_jumps_at_a3(sq):
    """Negative control: the present envelope (clipped at h0 + max|m|) jumps across a_3 = 0 at most points."""
    assert jump_survey(sq, sq.beta_i[2], "present", n=40, seed=7)["fails"] >= 20


def test_no_partner_limits_agree_across_beta_equal_one(sq):
    """At beta -> 1 the zero of x03^2 has partners on one side and none on the other; L0 and h_env(0) still have
    the same limit from both sides (Claim 3, the no-partner case)."""
    th = 0.7
    vals = {}
    for e in (1e-6, -1e-6, 1e-9, -1e-9):
        x = sq.X2 + 0.4 * sq.P1 + (1 + e) * sq.P2 + 0.3 * (np.cos(th) * sq.E1 + np.sin(th) * sq.E2)
        zs = sq.zeros(x)[3]
        L0, h_env = continuous_envelope(zs, sq.h0, sq.width)
        vals[e] = (L0, h_env(0.0))
    for e in (1e-6, 1e-9):
        assert abs(vals[e][0] - vals[-e][0]) <= 1e-6 * vals[e][0]
        assert abs(vals[e][1] - vals[-e][1]) <= 1e-6 * sq.h0
    assert abs(vals[1e-9][1] - vals[1e-6][1]) <= 1e-3 * sq.h0


def test_lemma_h6_conditions_next_to_the_hyperplanes(sq):
    """Run 39's P1b at small n: with the continuous field Lemma H6's hypotheses hold at every point next to the
    three hyperplanes (tau_eff > 0, (M_T) ratio < 1); with the present envelope (M_T) fails somewhere (control)."""
    new = hyperplane_survey(sq, "continuous", n=60, seed=39)
    old = hyperplane_survey(sq, "present", n=60, seed=39)
    assert all(v["points"] > 0 for v in new.values())
    assert all(v["tau_bad"] == 0 and v["ratio_bad"] == 0 and v["b_off_edges"] == 0 for v in new.values())
    assert sum(v["ratio_bad"] for v in old.values()) > 0


def test_end_field_amplitude_is_the_cutoff_times_the_envelope(sq):
    """h(x + s p1) = c(x + s p1) h_env(s): the line data are constant along p1."""
    rng = np.random.default_rng(3)
    for _ in range(20):
        x = sq.C.centre + rng.normal(size=4)
        zs = sq.zeros(x)[3]
        h_env = continuous_envelope(zs, sq.h0, sq.width)[1]
        for s in (-0.3, 0.0, 0.8):
            xs = x + s * sq.P1
            assert abs(sq.h(xs) - sq.cutoff(xs) * h_env(s)) <= 1e-9 * sq.h0
            assert abs(fc.mdot(sq.P1, xs - x)) < 1e-12
