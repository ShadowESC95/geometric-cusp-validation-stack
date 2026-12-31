"""The conditions (C1) to (C8) on the radii of Proposition CH (docs/GATE_6_CHAIN.md), in ball arithmetic."""
from fractions import Fraction as Fr

import pytest

pytest.importorskip("flint")
from geocusp import chain_radii as cr  # noqa: E402


@pytest.mark.parametrize("T", list(cr.CERTIFIED))
def test_every_radius_condition_holds_for_both_edge_pieces(T):
    result = cr.certify(T)
    for piece in ("first", "second"):
        assert len(result[piece]) == 45
        assert [name for name, (holds, _) in result[piece].items() if not holds] == []
    # the smallest margins decided in ball arithmetic are not at rounding level
    assert min(float(m.mid()) for piece in result.values() for _, m in piece.values() if m is not None) > 3e-3


def test_the_radius_conditions_can_fail():
    base, four = cr.CERTIFIED[Fr(17, 10)][0], cr.CERTIFIED[Fr(4)][0]
    # the radii of T = 1.7 at the reflected square: exactly one condition fails
    assert cr.failures(Fr(10, 17), base) == ["C3 T4: qbar_2 < 1"]
    assert len(cr.failures(Fr(1, 4), four)) == 9
    # the guard R_b = 0.3, R_Y = 0.05 of the first draft is not sufficient: the failures run 47b recorded, and the
    # two conditions added after it (R_x = R_b, r_0 <= Rt/5)
    old = cr.failures(Fr(17, 10), dict(base, Rb="0.3", RY="0.05", Rx="0.1", r0="1/220", rmax="0.02"))
    assert old == ["C2 T4: qbar_1 < 1", "C2 tube, b <= R_b", "C3 T4: qbar_2 < 1", "C4 tube around (3,4)",
                   "C5 M1: 2 R_Y < c1", "C5 R_x = R_b", "C6 Q: c1 >= 2.4 R_Y", "C8 r0 <= Rt/5"]


def test_a_missing_enclosure_is_an_error():
    """A NaN on one subinterval must not drop out of the maximum (found by an internal review)."""
    from flint import arb

    calls = iter(range(cr.SUBINTERVALS))

    def f(x):
        return arb("nan") if next(calls) == 7 else x

    with pytest.raises(ArithmeticError):
        cr._sup(f, arb(0), arb(1))


def test_the_conditions_hold_for_every_T_from_a_quarter_to_four():
    intervals = cr.cover()
    assert intervals[0][0] == Fr(1, 4) and intervals[-1][1] == 4
    assert all(x[1] == y[0] and x[0] < x[1] for x, y in zip(intervals, intervals[1:]))
    # the range is its own reflection, so it serves both edge pieces; the sets are not interchangeable
    quarter, four = cr.RANGE[0][2], cr.RANGE[1][2]
    for lo, hi, P in ((Fr(1, 4), Fr(26, 100), four), (Fr(39, 10), Fr(4), quarter), (Fr(1, 2), Fr(51, 100), four)):
        assert [name for name, (holds, _) in cr.conditions(lo, P, hi, n=400).items() if not holds]
        with pytest.raises(ArithmeticError):
            cr.cover(((lo, hi, P),), pieces=1)
