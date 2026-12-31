"""GATE_6_PROOF section 6, part 18: the dimensions at integer eta do not depend on t/s. Two necessary conditions."""
import cmath
import math

import pytest
import sympy as sp

from geocusp.twisted_basis import character_sum, critical_point_count


@pytest.mark.parametrize("x", [sp.Rational(10, 17), sp.Rational(-2, 5)])
def test_euler_characteristic(x):
    """h^4 - h^3 + h^2 = 3 critical points for generic exponents, on both sides of t/s = 0."""
    beta = (sp.Rational(2, 7), sp.Rational(-3, 11), sp.Rational(5, 13), sp.Rational(1, 17))
    assert critical_point_count(sp.Rational(3, 19), beta, s=sp.Integer(1), t=x) == 3


def test_the_count_changes_where_the_family_degenerates():
    beta = (sp.Rational(2, 7), sp.Rational(-3, 11), sp.Rational(5, 13), sp.Rational(1, 17))
    assert critical_point_count(sp.Rational(3, 19), beta, s=sp.Integer(1), t=sp.Integer(-1)) != 3


def test_h2_is_one_at_a_point_not_used_before():
    """At t/s = 4 mod 7, p = 1/3, the sum over F_343 exceeds what h^2 = 0 allows (Lemma E), and has part 15's shape."""
    q, root = 343, [cmath.exp(2j * math.pi * k / 6) for k in range(6)]
    sums = [character_sum("U_B", 7, r, 1, 4, (-2, 2, -2, 2), 6, 3, "table") for r in (1, 2, 3)]
    for j in (1, 5):                                              # the two embeddings
        assert abs(sum(h * root[j * k % 6] for k, h in enumerate(sums[-1]))) > 20 * q ** 2 + 17 * q ** 2.5
    values = [sum(h * root[k] for k, h in enumerate(s)) for s in sums]
    fits = [k for k in range(6) if all(abs(v - root[k * r % 6] * (7 ** (3 * r) - 3 * 7 ** (2 * r) + 4 * 7 ** r) - 7 ** r) < 1e-3
                                       for r, v in enumerate(values, 1))]
    assert len(fits) == 1
