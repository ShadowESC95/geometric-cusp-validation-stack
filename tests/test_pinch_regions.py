"""The collinear pinch in the twistor chart and the weights of its blow-up (exact)."""
import sympy as sp

from geocusp import pinch_regions as pr


def test_pinch_locus_is_the_two_null_lines_through_the_cusp():
    a, b, c, d = sp.symbols("a b c d")
    out = {(n1, n2): sols for n1, n2, sols in pr.pinch_locus()}
    assert out[("a", "d")] == []
    assert out[("d", "ad-bc")] == [{b: 0, c: 0, d: 0}]
    assert out[("a", "ad-bc")] == [{a: 0, b: 0, c: 0}]


def test_weights_of_the_blow_up():
    r = pr.fan_report()
    assert r["112_alone_orbifold_index_2"]
    assert r["symmetric_fan_smooth_and_nc"]
    assert r["log_poles_exactly_on_tie_rays"]
    assert r["real_structure_fixes_only_112"]
