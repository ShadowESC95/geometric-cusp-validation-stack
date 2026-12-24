"""Tameness of the keyhole chain by deforming its exponents (GATE_6_GLOBAL section 7: Lemma B, Proposition D,
Corollary D).

Criteria fixed before the runs they repeat (D6, D9, D10, D11, D13 of the record):
- s* raises the exponent of every divisor met by the closure of each edge piece by at least 2, and M_{s*} has poles
  only on divisors the chain does not meet;
- with three exponents (X3, X4, m) no deformation exists (E_inf and E34 have opposite rows), and with T1' and T2'
  added to the met list none exists either;
- the identities of Lemma B hold symbolically in T, and its lower bounds hold on sampled points of the chain;
- along E_inf the X_i have order -2, m order -1 and the Jacobian order -6;
- with Singular: the arrangement without X4 (which does not involve T) fails to cross normally only on T1' and T2'
  or at alpha in {0, -1} of the F charts, and its three controls fail; at the point where the edge (3,4) crosses
  beta = 0 the blown-up charts cross normally and the unblown control does not.
The Singular tests are skipped without a Singular binary (GEOCUSP_SINGULAR, a path saved in Cusp Studio, or the
PATH)."""
from fractions import Fraction

import pytest

from geocusp import chain_tameness as ct
from geocusp import singular_checks as sc

needs_singular = pytest.mark.skipif(sc.find_singular() is None, reason="needs Singular (PATH or GEOCUSP_SINGULAR)")


@pytest.mark.parametrize("piece", [1, 2])
def test_deformation_raises_every_met_divisor_and_its_poles_lie_off_the_chain(piece):
    r = ct.deformation_check(piece)
    assert r["raises_all_by_2"] and r["min_raise"] == 2
    unmet = ct.UNMET_FIRST if piece == 1 else ct.UNMET_SECOND
    assert set(r["poles_only_on_unmet"]) <= set(unmet)
    rows = ct.ROWS_FIRST if piece == 1 else ct.ROWS_SECOND
    assert not set(rows) & set(unmet)


def test_no_deformation_with_three_exponents_or_with_t1_and_t2_met():
    three = {k: r[2:] for k, r in ct.ROWS_FIRST.items()}
    assert ct.lp_optimum(three) <= 1e-9
    cert = ct.farkas_certificate(three, size=2)
    assert cert is not None and ({"E_inf", "E34"} <= set(cert) or {"I'", "E34"} <= set(cert))
    both = dict(ct.ROWS_FIRST, **{k: ct.UNMET_FIRST[k] for k in ("T1'", "T2'")})
    assert ct.lp_optimum(both) <= 1e-9
    cert = ct.farkas_certificate(both, size=3)
    assert cert is not None
    assert all(sum(c * both[k][j] for k, c in cert.items()) == 0 for j in range(5))
    assert ct.lp_optimum(ct.ROWS_FIRST) > 3


def test_lemma_b_identities_hold_symbolically_in_t():
    res = ct.lemma_b_identities()
    assert len(res) == 12 and all(res.values()), [k for k, v in res.items() if not v]


@pytest.mark.parametrize("T", [Fraction(17, 10), Fraction(10, 17)])
def test_lemma_b_lower_bounds_on_the_chain(T):
    worst = ct.keyhole_bounds(T, n_base=150, n_fibre=16, seed=3)
    for k in ("X1", "X2", "X3", "X4"):
        assert worst[k] >= 1 - 1e-20, (k, worst[k])
    assert worst["X2_monomial"] >= 1


def test_orders_along_e_infinity():
    ch = ct.zbar_charts(names=["G_w", "G_c", "P_w"])
    for name in ("G_w", "G_c"):
        o = ch[name]["orders"]["N"]
        assert [o[k] for k in ("X1", "X2", "X3", "X4", "m", "J")] == [-2, -2, -2, -2, -1, -6]
    o = ch["P_w"]["orders"]["M"]
    assert [o[k] for k in ("X1", "X2", "X3", "X4", "m")] == [-2, -2, -2, -2, -1]


def test_e34_closed_forms():
    assert all(ct.e34_closed_forms(T) for T in (Fraction(17, 10), Fraction(10, 17), Fraction(1), Fraction(5)))


@needs_singular
def test_arrangement_without_x4_crosses_normally_off_t1_t2_and_the_cusps():
    ch = ct.zbar_charts(with_x4=False, jacobian=False)
    assert not any("a" in f.replace("al", "") for c in ch.values() for f in c["factors"])
    r = ct.classify_t_free(ch, ct.run_charts(ch))
    assert r["passed"], [line for line in r["components"] if line[-1] == "neither" and not line[0].startswith("ctrl")]
    kinds = [line[-1] for line in r["components"] if not line[0].startswith("ctrl")]
    assert kinds.count("on T1' and T2'") == 14 and kinds.count("alpha in {0, -1}") == 4


@needs_singular
@pytest.mark.parametrize("T", [Fraction(17, 10), Fraction(5)])
def test_beta_zero_crosses_e34_normally(T):
    ch = ct.e34_charts(T)
    r = ct.classify_e34(ch, ct.run_charts(ch, T), T)
    assert r["blown_up_charts_normal"] and r["control_contains_crossing"]
