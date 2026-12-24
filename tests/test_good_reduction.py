"""Good reduction at eta in Z (GATE_6_PROOF, part 17; run 33).

The exact unit conditions (each +-2^a s^b t^c (s+t)^d), the model resolutions with normal crossings over the
integers (Singular), the locus without normal crossings over F_l at one good point and at a bad one (Singular), and
the inequality of Lemma E on sums computed here: it excludes h2 = 0 at Proposition N's point with h4 = 5, and at a
point of run 27 with Proposition M's bounds; it does not hold at eta = 1/2, nor at a smaller r.
"""
from fractions import Fraction as Fr

import pytest
import sympy as sp

from geocusp import good_reduction as gr
from geocusp import twisted_basis as tb


def _singular():
    from geocusp.singular_checks import find_singular
    exe = find_singular()
    if not exe:
        pytest.skip("Singular not found (PATH or GEOCUSP_SINGULAR)")
    return exe


def test_clean2_accepts_and_rejects():
    s, t = sp.symbols("s t")
    assert gr.clean2(16 * s ** 4 * t ** 4 * (s + t) ** 4)[0]
    assert gr.clean2(-sp.Rational(1, 4) * s * (s + t))[0]
    assert not gr.clean2(3 * s)[0]           # an odd prime in the constant
    assert not gr.clean2(s - t)[0]           # a factor other than s, t, s + t
    assert not gr.clean2(sp.Integer(0))[0]


def test_unit_conditions():
    res = gr.unit_conditions()
    assert res["ok"]
    assert all(ok for _, _, ok in res["items"])
    assert len(res["items"]) == 163
    assert sum(1 for _, f, _ in res["items"] if f == 1) == 62          # identities, recorded as 1
    val = {n: f for n, f, _ in res["items"]}
    s, t = sp.symbols("s t")
    assert sp.expand(val["E1 det of Gbar"] - 16 * s ** 4 * t ** 4 * (s + t) ** 4) == 0
    for b, sq in ((1, t), (2, s), (3, t), (4, s)):                      # A = t^2 at c_1, c_3 and s^2 at c_2, c_4
        assert sp.expand(val[f"corner c_{b}: A"] - sq ** 2) == 0
        assert sp.expand(val[f"corner c_{b}: Jacobian of (F, z_a, z_c, a, b)"] ** 2
                         - 64 * sq ** 2 * s ** 2 * t ** 2 * (s + t) ** 2) == 0
    for e, mu, c in (("(1,2)", 3, 2 * s), ("(2,3)", 1, 2 * s), ("(3,4)", 1, 2 * s), ("(4,1)", 2, -2 * t)):
        assert sp.expand(val[f"edge {e}: Jacobian of (F, u, a, b, Z{mu}) on the open line, divided by A B"] - c) == 0
    assert {I: len(v) for I, v in res["kernels"].items() if v} == {
        (0,): 1, (1,): 1, (2,): 1, (3,): 1, (4,): 1, (1, 2): 2, (1, 4): 2, (2, 3): 2, (3, 4): 2,
        (0, 1, 2): 1, (0, 1, 4): 1, (0, 2, 3): 1, (0, 3, 4): 1,
        (1, 2, 3): 1, (1, 2, 4): 1, (1, 3, 4): 1, (2, 3, 4): 1}


def _toric_charts(vs, centres):
    """Independent count: the maximal cones after star subdivisions of the orthant along the cones of the centres
    (each a pair of coordinates), each taken where its cone is still a face."""
    n = len(vs)
    e = [tuple(int(i == j) for j in range(n)) for i in range(n)]
    fan = [frozenset(e)]
    for _, (x, y) in centres:
        rx, ry = e[vs.index(x)], e[vs.index(y)]
        new = tuple(a + b for a, b in zip(rx, ry))
        out = []
        for cone in fan:
            if rx in cone and ry in cone:
                out += [(cone - {rx}) | {new}, (cone - {ry}) | {new}]
            else:
                out.append(cone)
        fan = out
    return len(fan)


def test_chart_counts():
    """The charts of each model agree with the toric count (review 25: a bug in the strict transforms gave 4 charts,
    not 6, for the four planes)."""
    for name, vs, cs, centres, _ in gr._models():
        assert len(gr._charts(vs, cs, centres)) == _toric_charts(list(vs), centres), name
    four = [m for m in gr._models() if m[0] == "strata 12, 23, 34, 41"][0]
    assert len(gr._charts(*four[1:4])) == 6


def test_model_resolutions():
    exe = _singular()
    for name, expect, primes, fails in gr.model_resolutions(exe):
        if not expect:                       # the unresolved models are not normal crossings
            assert primes is None and fails, name
        elif name == "vertex":
            assert primes == [2], name
        else:
            assert primes == [], name


def test_nc_locus_mod_l():
    exe = _singular()
    kern = gr.unit_conditions()["kernels"]
    assert all(a for _, a in gr.nc_locus_mod_l(1, 3, 13, kern, exe))
    assert all(a for _, a in gr.nc_locus_mod_l(1, 2, 5, kern, exe))
    bad = [I for I, a in gr.nc_locus_mod_l(1, 4, 5, kern, exe) if not a]     # s + t = 0 mod 5: must disagree
    assert () in bad and len(bad) > 5


def test_weight_six_at_proposition_n_point():
    """(s, t) = (1, 3), N = 4, a = 1, eta = 0, l = 5: r = 2 excludes h2 = 0 given h4 = 5 (Lemma E with h3 = 2);
    Proposition M's bounds are not reached at that size, and at eta = 1/2 |S_2| <= 3 q^2."""
    pytest.importorskip("flint")
    h = tb.character_sum("U_B", 5, 2, Fr(1), Fr(3), (3, 1, 3, 1), 4, 2, method="table")
    assert h == [72717, 79624, 86542, 79624]
    assert all(gt for _, gt, _ in gr.weight_six_test(h, 4, 25, 5, 2))
    assert all(le for _, _, le in gr.weight_six_test(h, 4, 25, 20, 17))
    h0 = tb.character_sum("U_B", 5, 2, Fr(1), Fr(3), (3, 1, 3, 1), 4, 0, method="table")
    assert all(le for _, _, le in gr.weight_six_test(h0, 4, 25, 3, 0))


def test_weight_six_at_a_point_of_run_27():
    """(l, N, a, (s, t)) = (7, 3, 1, (1, 1)), r = 3, as order 6 with the quadratic character on 16G: the histogram of
    run 27 and Proposition M's bound 20 q^2 + 17 q^(5/2) exceeded in both embeddings; at r = 2 it is not."""
    pytest.importorskip("flint")
    h3 = tb.character_sum("U_B", 7, 3, Fr(1), Fr(1), (4, 2, 4, 2), 6, 3, method="table")
    assert h3 == [2286782988, 2280115746, 2266781394, 2260114965, 2266781394, 2280115746]
    assert all(gt for _, gt, _ in gr.weight_six_test(h3, 6, 343, 20, 17))
    h2 = tb.character_sum("U_B", 7, 2, Fr(1), Fr(1), (4, 2, 4, 2), 6, 3, method="table")
    assert not any(gt for _, gt, _ in gr.weight_six_test(h2, 6, 49, 20, 17))
