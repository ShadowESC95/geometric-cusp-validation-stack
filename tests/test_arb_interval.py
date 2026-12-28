"""The Arb interval engine and the box-by-box recheck of the interval covers (run 42).

Criteria fixed before run 42, repeated here on subsets of its boxes:
- every enclosure of the engine contains the values at sampled points (50-digit mpmath);
- on every box rechecked, every condition holds with Arb and no boolean differs from mpmath's result.
Added after run 42 (post hoc check 42b and the internal review), and labelled as such:
- sin and cos agree with mpmath.iv's to 1e-14 (exact images);
- the reported floats agree with mpmath's to 1e-12 on the uniform and scaled covers;
- conversions, large arguments, exact rational arithmetic and (R7) on the phase boxes.
"""
import random
from fractions import Fraction

import mpmath as m
import numpy as np
import pytest

flint = pytest.importorskip("flint")

from geocusp import arb_interval as ai  # noqa: E402


def _to_mp(x):
    return m.mpf(x.mid().str(60, radius=False))


def _random_interval(rng):
    c = rng.choice([rng.uniform(-3, 3), 10 ** rng.uniform(-12, 3), -(10 ** rng.uniform(-12, 3))])
    w = abs(c) * 10 ** rng.uniform(-15, -1) + rng.choice([0, 10 ** rng.uniform(-14, -2)])
    lo, hi = c - w, c + w
    if rng.random() < 0.1:
        lo, hi = 0.0, abs(hi)
    return lo, hi


def test_enclosures_contain_sampled_values():
    rng = random.Random(42)
    ops = {
        "add": (lambda A, B: A + B, lambda x, y: x + y),
        "sub": (lambda A, B: A - B, lambda x, y: x - y),
        "mul": (lambda A, B: A * B, lambda x, y: x * y),
        "div": (lambda A, B: A / B, lambda x, y: x / y),
        "pow2": (lambda A, B: A ** 2, lambda x, y: x ** 2),
        "pow5": (lambda A, B: 3 - A ** 5 / 7, lambda x, y: 3 - x ** 5 / 7),
        "sqrt": (lambda A, B: ai.sqrt(A), lambda x, y: m.sqrt(x)),
        "sin": (lambda A, B: ai.sin(A), lambda x, y: m.sin(x)),
        "cos": (lambda A, B: ai.cos(A), lambda x, y: m.cos(x)),
        "chain": (lambda A, B: ai.sqrt(A * A + 1) * ai.cos(B) - 0.75 * A / (1 + B * B) + ai.iv.pi,
                  lambda x, y: m.sqrt(x * x + 1) * m.cos(y) - m.mpf(0.75) * x / (1 + y * y) + m.pi),
    }
    names = list(ops)
    checked = outside = 0
    with m.workdps(50), ai.engine("arb"):
        for trial in range(3000):
            (a0, a1), (b0, b1) = _random_interval(rng), _random_interval(rng)
            f_iv, f_pt = ops[names[trial % len(names)]]
            try:
                R = f_iv(ai.ArbInterval([a0, a1]), ai.ArbInterval([b0, b1]))
            except (ArithmeticError, ZeroDivisionError):
                continue
            lo, hi = _to_mp(R.a), _to_mp(R.b)
            for k in range(12):
                x = m.mpf(a0) + (m.mpf(a1) - m.mpf(a0)) * (m.mpf(k) / 11)
                y = m.mpf(b0) + (m.mpf(b1) - m.mpf(b0)) * m.rand()
                v = f_pt(x, y)
                tol = m.mpf(10) ** -45 * (1 + abs(v))
                checked += 1
                outside += not (lo - tol <= v <= hi + tol)
    assert checked > 25000 and outside == 0


def test_sin_cos_are_exact_images():
    rng = random.Random(1)
    m.iv.dps = 30
    for _ in range(1000):
        a = rng.uniform(-10, 10)
        b = a + 10 ** rng.uniform(-6, 0.7)
        A = ai.ArbInterval([a, b])
        for f, g in ((ai.sin, m.iv.sin), (ai.cos, m.iv.cos)):
            R, M = f(A), g(m.iv.mpf([a, b]))
            assert abs(float(R.a) - float(M.a)) <= 1e-14 and abs(float(R.b) - float(M.b)) <= 1e-14


def test_engine_context_restores_state():
    from mpmath import iv as mp_iv

    from geocusp import certificate_iv as ci
    prec = flint.ctx.prec
    with ai.engine("arb"):
        assert ci.iv is ai.iv and flint.ctx.prec == ai.PREC
    assert ci.iv is mp_iv and flint.ctx.prec == prec


def _indices(n, k, seed):
    rng = np.random.default_rng(seed)
    ends = [0, 1, n // 2, n - 2, n - 1]
    return sorted(set(ends) | set(int(i) for i in rng.choice(n, size=k, replace=False)))


@pytest.mark.parametrize("kind,region,a,b,n,seed", [
    ("certificate", "--", 0.055, 3.087, 12128, 1),
    ("certificate", "+-", 0.02, 3.087, 12268, 2),
    ("phase", "+-", 0.02, 3.087, 12268, 3),
    ("phase", "-+", 0.0, 0.02, 80, 4),
])
def test_uniform_covers_recheck(kind, region, a, b, n, seed):
    r = ai.uniform_recheck(kind, region, a, b, n, _indices(n, 8, seed))
    assert r["arb_failures"] == 0
    assert r["boxes_with_differences"] == 0, [x["differences"][:3] for x in r["results"] if x["differences"]]


def test_scaled_cover_recheck():
    from geocusp import scaled_limit as sl
    for region, end in sl.CASES:
        for index in (0, 57, 99):
            x = ai.scaled_box(region, end, 0.1, 100, index)
            assert x["arb_passes"] and not x["differences"], (region, end, index, x["differences"][:3])
        lim = ai.scaled_limit_point(region, end)
        assert "error" not in lim["arb"] and not lim["differences"]


def test_differences_sees_a_changed_value():
    a = {"ok": True, "x": 0.1908, "v": [1.0, 2.0]}
    assert ai.differences(a, dict(a)) == []
    assert ai.differences(a, {**a, "x": 0.1908 + 2e-12})
    assert ai.differences(a, {**a, "ok": False})
    assert ai.differences(a, {**a, "v": [1.0]})


def test_conversions_are_exact_and_signed():
    with ai.engine("arb"):
        for v in (m.mpf(-3), m.mpf("-0.1"), m.mpf(2) ** -80, m.mpf(0), -2.5, np.float64(-1e-300), np.longdouble(1) / 3):
            r = ai.ArbInterval(v)
            exact = m.mpf(v) if not isinstance(v, np.longdouble) else None
            if exact is not None:
                assert _to_mp(r.a) == exact == _to_mp(r.b)
            else:
                num, den = v.as_integer_ratio()
                assert _frac(r.a) == _frac(r.b) == Fraction(num, den)
        for bad in (m.inf, -m.inf, m.nan, float("inf"), float("nan")):
            with pytest.raises(ArithmeticError):
                ai.ArbInterval(bad)
        with pytest.raises(TypeError):
            ai.ArbInterval(1) == ai.ArbInterval(1)


def test_sin_cos_with_large_arguments():
    with ai.engine("arb"):
        for c in ("9e21", "1e17", "123456789012345678"):
            x = ai.ArbInterval([c, f"{c}"]) + ai.ArbInterval([0, 2.05])
            for f in (ai.sin, ai.cos):
                r = f(x)
                assert r.a == -1 and r.b == 1


def _frac(x):
    """An exact Arb point as a Fraction."""
    from fractions import Fraction as Fr
    assert x.rad() == 0
    man, exp = x.man_exp()
    return Fr(int(man)) * Fr(2) ** int(exp)


def test_exact_rational_arithmetic():
    from fractions import Fraction as Fr
    rng = random.Random(7)
    with ai.engine("arb"):
        for _ in range(2000):
            a = sorted(Fr(rng.randint(-10**6, 10**6), rng.randint(1, 10**4)) for _ in range(2))
            b = sorted(Fr(rng.randint(-10**6, 10**6), rng.randint(1, 10**4)) for _ in range(2))
            A, B = ai.ArbInterval([a[0], a[1]]), ai.ArbInterval([b[0], b[1]])
            pts = [(x, y) for x in a for y in b]
            for R, vals in ((A + B, [x + y for x, y in pts]), (A - B, [x - y for x, y in pts]),
                            (A * B, [x * y for x, y in pts]), (A ** 3, [x ** 3 for x in a])):
                lo, hi = min(vals), max(vals)
                assert _frac(R.a) <= lo and _frac(R.b) >= hi
            if b[0] > 0 or b[1] < 0:
                vals = [x / y for x, y in pts]
                R = A / B
                assert _frac(R.a) <= min(vals) and _frac(R.b) >= max(vals)
            else:
                with pytest.raises(ZeroDivisionError):
                    A / B


def test_phase_pass_flag_includes_r7():
    x = ai.uniform_box("phase", "+-", 0.02, 0.02025)
    assert x["arb_passes"] and x["arb"]["R7_outer_exact"] is True
