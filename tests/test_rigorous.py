"""Arb enclosures of the Mellin-Barnes function (geocusp.rigorous; optional package python-flint)."""
import mpmath as mp
import pytest

flint = pytest.importorskip("flint")

from geocusp import feynman_contour as fc
from geocusp import lorentzian_edges as le
from geocusp import rigorous


def test_enclosures_contain_the_quadrature_values():
    """The balls are narrower than 1e-14 and contain the values of the mpmath quadrature that the
    documents quote, for the four cases of GATE_6_CONTOUR section 12 D."""
    first, second = fc.Contour(region="--", angle=1.1), fc.tuned_contour("--", 2.0)
    old = mp.mp.dps
    mp.mp.dps = 25
    try:
        for p, eta, contour in ((0, "0.45", first), ("0.2", "0.45", first), (("0.1", "0.4"), "0.45", first),
                                (0, "0.3", second)):
            ratio = float(contour.s / contour.t)
            ball = rigorous.enclose_double_pole(p, eta, ratio)
            exponent = mp.mpc(*p) if isinstance(p, tuple) else mp.mpf(p)
            value = le.regulated_double_pole_complex(exponent, mp.mpf(eta), mp.mpf(ratio), 0)
            radius = max(float(ball.real.rad()), float(ball.imag.rad()))
            assert radius < 1e-14
            assert abs(float(ball.real.mid()) - float(mp.re(value))) < 1e-13 + radius
            assert abs(float(ball.imag.mid()) - float(mp.im(value))) < 1e-13 + radius
    finally:
        mp.mp.dps = old
    assert abs(rigorous.enclosure_report(0, "0.45", float(first.s / first.t))["real"] - 2.850891082338) < 1e-11


def test_enclosure_tends_to_four_times_sinc_and_checks_its_arguments():
    """At eta = 1e-6 the ball lies within 1e-4 of 4 sin(pi p)/(pi p), the double pole of Theorem 1."""
    ball = rigorous.enclose_double_pole("0.3", "0.000001", "1")
    limit = 4 * mp.sin(mp.pi * mp.mpf("0.3")) / (mp.pi * mp.mpf("0.3"))
    assert abs(float(ball.real.mid()) - float(limit)) < 1e-4 and float(ball.real.rad()) < 1e-8
    for bad in (dict(p=0, eta="1.2", ratio=1), dict(p="0.9", eta="0.4", ratio=1), dict(p=0, eta="0.3", ratio=-1),
                dict(p=("0", "25"), eta="0.3", ratio=1)):
        with pytest.raises(ValueError):
            rigorous.enclose_double_pole(**bad)
