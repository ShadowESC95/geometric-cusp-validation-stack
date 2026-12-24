"""D-module integration of the Baikov twist (GATE_6_PROOF, part 16; geocusp.dmodule_integration).

Criteria fixed before run 32: the calibrations must give their known dimensions with the exact rank over Q
equal to the rank modulo the primes; the relation builder must agree with an independent computation of
(D^a P)|_{x=0}; the operators must annihilate u; a corrupted kernel must fail the exact check. The calibrations
f2 and e9 were added after the registration (f2 from review 23); c4 was among the registered ones. The checks
of saved ranks against their basis and of the lower bound at the last batch were added after review 24.
"""
import itertools
from fractions import Fraction

import pytest
import sympy as sp

from geocusp import dmodule_integration as di

flint = pytest.importorskip("flint")

# Groebner bases written by Singular (gb_script) for three calibrations:
# c4: x y (1-x-y) with trivial twist (H^2 of C^2 minus 3 lines: 3); l0 = 4.
# f2: u = q^(-1/2) x^(-5/4) y^(-3/4), q = 1 - x^2 - y^2 + x y (Singular's integralModule: 4); l0 = 9.
# e9: D/(x Dx + 5, y Dy + 4, z Dz + 3) on C^3 (Singular's integralModule: 1); l0 = 9, 660 relations in 220
#     coordinates, so many batch flushes with the batch below.
C4 = (["y*Dx*Dy+y*Dy^2+y*Dy-Dx-2*Dy-1", "x*Dx*Dy+y*Dy^2+y*Dy-3*Dy-1",
       "x*Dx^2-y*Dy^2+x*Dx-y*Dy-2*Dx+2*Dy", "x*y*Dy^2-y^2*Dy^2+x*y*Dy-y^2*Dy-x*Dx-2*x*Dy+3*y*Dy-x+y"],
      [1, 1, 1, 0], 4, ("x", "y"), ("Dx", "Dy"), 3)
F2 = (["4*y*Dx^2*Dy-4*y*Dx*Dy^2+4*y*Dy^3-7*Dx^2-4*y*Dy+13*Dx*Dy-19*Dy^2+7",
       "2*x*Dx^2*Dy-4*x*Dx*Dy^2+2*y*Dx*Dy^2-4*y*Dy^3+4*y*Dy-14*Dx*Dy+28*Dy^2-7",
       "4*x*Dx^3-8*x*Dx^2*Dy+12*x*Dx*Dy^2-4*y*Dx*Dy^2+8*y*Dy^3-4*x*Dx-21*Dx^2-8*y*Dy+43*Dx*Dy-65*Dy^2+23",
       "4*x*y*Dx*Dy^2-4*y^2*Dx*Dy^2+4*x*y*Dy^3+8*y^2*Dy^3-7*x*Dx^2-4*x*y*Dy-8*y^2*Dy+13*x*Dx*Dy+28*y*Dx*Dy"
       "-19*x*Dy^2-56*y*Dy^2+7*x+14*y",
       "6*x*Dx*Dy^3+6*y*Dy^4-2*x*Dx*Dy-4*y*Dx*Dy-6*y*Dy^2-36*Dy^3+7*Dx+9*Dy",
       "24*y^2*Dx*Dy^3-24*x*y*Dy^4-24*y^2*Dy^4-8*x*y*Dx*Dy-16*y^2*Dx*Dy+24*x*y*Dy^2+24*y^2*Dy^2-18*x*Dx*Dy^2"
       "-162*y*Dx*Dy^2+90*x*Dy^3+180*y*Dy^3+28*y*Dx-18*x*Dy-36*y*Dy+126*Dx*Dy-252*Dy^2+63",
       "48*x^2*y*Dy^4+48*x*y^2*Dy^4+48*y^3*Dy^4+16*x^2*y*Dx*Dy+16*x*y^2*Dx*Dy-32*y^3*Dx*Dy-48*x^2*y*Dy^2"
       "-48*x*y^2*Dy^2-48*y^3*Dy^2+36*x^2*Dx*Dy^2+324*y^2*Dx*Dy^2-180*x^2*Dy^3-684*x*y*Dy^3-936*y^2*Dy^3"
       "-56*x*y*Dx+56*y^2*Dx+567*x*Dx^2+36*x^2*Dy+396*x*y*Dy+720*y^2*Dy-1305*x*Dx*Dy-2268*y*Dx*Dy"
       "+2043*x*Dy^2+4536*y*Dy^2-693*x-1134*y"],
      [2, 2, 2, 1, 3, 2, 1], 9, ("x", "y"), ("Dx", "Dy"), 4)
E9 = (["z*Dz-2", "y*Dy-3", "x*Dx-4"], [0, 0, 0], 9, ("x", "y", "z"), ("Dx", "Dy", "Dz"), 1)


def _gb(case):
    polys, m, l0, xs, ds, _ = case
    return di.GB.from_strings(polys, m, l0, xs, ds)


@pytest.mark.parametrize("case", [C4, F2, E9], ids=["c4", "f2", "e9"])
def test_calibrations_rank_and_exact_kernel(case):
    gb, expected = _gb(case), case[-1]
    batch = 7 if len(gb.columns()) < 100 else 50                  # small batches exercise the carried basis
    res = [di.rank_mod_p(gb, p, batch=batch) for p in di.PRIMES]
    assert [r.dim for r in res] == [expected] * 3
    rows = [[r.get(j, 0) for j in range(len(gb.columns()))]
            for r in gb.relations(lambda c: flint.fmpq(c.numerator, c.denominator))]
    assert len(gb.columns()) - flint.fmpq_mat(rows).rref()[1] == expected      # the rank over Q is the same
    vecs = di.lift_kernel(res)
    assert vecs is not None and di.verify_kernel(gb, vecs) == 0


def test_corrupted_kernel_fails():
    gb = _gb(F2)
    res = [di.rank_mod_p(gb, p) for p in di.PRIMES]
    vecs = di.lift_kernel(res)
    f = next(iter(vecs[0]))
    vecs[0][f] += 1                                                  # one entry off by one
    assert di.verify_kernel(gb, vecs) > 0


def test_lower_bound_violation_is_reported():
    with pytest.raises(ArithmeticError):
        di.rank_mod_p(_gb(F2), di.PRIMES[0], batch=3, lower=5)      # dim is 4 < 5
    with pytest.raises(ArithmeticError):                             # also when only the last flush sees it
        di.rank_mod_p(_gb(F2), di.PRIMES[0], batch=10**9, lower=5)


def test_saved_ranks_must_belong_to_the_basis(tmp_path):
    gb, other = _gb(F2), _gb(C4)
    r = di.rank_mod_p(gb, di.PRIMES[0])
    di._save(tmp_path / "f2", r)
    assert di._load(tmp_path / "f2", di.PRIMES[0], gb).free == r.free
    with pytest.raises(ValueError):
        di._load(tmp_path / "f2", di.PRIMES[0], other)               # a stale file for another ideal
    vecs = di.lift_kernel([di.rank_mod_p(gb, p) for p in di.PRIMES])
    with pytest.raises(ValueError):
        di.verify_kernel(other, vecs)                                # indices outside the other basis
    mixed = [di.rank_mod_p(gb, di.PRIMES[0]), di.rank_mod_p(other, di.PRIMES[1])]
    assert di.lift_kernel(mixed) is None


def test_relations_against_the_action_on_exponentials():
    """(D^a P)|_{x=0}, as a polynomial in D, is (D^a (P e^{xi.x}))|_{x=0} with D -> xi: an independent check."""
    gb = _gb(F2)
    xs, xi = sp.symbols("x y"), sp.symbols("u v")
    cols = gb.columns()
    rows = list(gb.relations(lambda c: c))
    k = 0
    for gi, mi in zip(gb.terms, gb.m):
        P = sum(sp.Rational(c.numerator, c.denominator) * xs[0]**b[0] * xs[1]**b[1] * xi[0]**g[0] * xi[1]**g[1]
                for c, b, g in gi) * sp.exp(xi[0] * xs[0] + xi[1] * xs[1])
        for a in (a for a in itertools.product(range(gb.l0 - mi + 1), repeat=2) if sum(a) <= gb.l0 - mi):
            if k % 9 == 0:                                            # every ninth relation (the check is slow)
                d = P
                for v, ak in zip(xs, a):
                    d = sp.diff(d, v, ak) if ak else d
                want = sp.Poly(sp.expand(d.subs({xs[0]: 0, xs[1]: 0})), *xi)
                got = sum(sp.Rational(val.numerator, val.denominator) * xi[0]**cols[j][0] * xi[1]**cols[j][1]
                          for j, val in rows[k].items())
                assert sp.expand(got - want.as_expr()) == 0
            k += 1
    assert k == len(rows) == gb.relation_count()


def test_operators_annihilate_u():
    """At (s,t,p,eta) = (-1,-3,1/4,0), every operator kills u = G^(-1/2) prod z_i^b_i; a wrong p does not."""
    g, ops = di.annihilator("-1", "-3", "1/4", "0")
    x, D = sp.symbols("x1:5"), sp.symbols("D1:5")
    G = sp.sympify(g.replace("^", "**"), locals=dict(zip(map(str, x), x)))

    def dlog(p):
        b = [-(1 + p), -(1 - p), -(1 + p), -(1 - p)]
        return [sp.Rational(-1, 2) * sp.diff(G, xi) / G + bi / xi for xi, bi in zip(x, b)]

    names = {**dict(zip(map(str, x), x)), **dict(zip(map(str, D), D))}
    for wrong, p in ((False, sp.Rational(1, 4)), (True, sp.Rational(1, 3))):
        lu = dlog(p)
        vals = []
        for op in ops:
            e = sp.expand(sp.sympify(op.replace("^", "**"), locals=names))
            c0 = e.subs({d: 0 for d in D})
            vals.append(sp.simplify(sum(e.coeff(d) * l for d, l in zip(D, lu)) + c0))
        assert all(v == 0 for v in vals) != wrong
    assert len(ops) == 10


def test_parser_and_zero_element():
    t = di.parse_poly("-3/4*x1^2*D3+x2*D1^10-7", ("x1", "x2"), ("D1", "D3"))
    assert t == [(Fraction(-3, 4), (2, 0), (0, 1)), (Fraction(1), (0, 1), (10, 0)), (Fraction(-7), (0, 0), (0, 0))]
    with pytest.raises(ValueError):
        di.GB.from_strings(["0"], [0], 1, ("x",), ("Dx",))
    with pytest.raises(ValueError):
        di.GB.from_strings(["x*Dx^2"], [3], 1, ("x",), ("Dx",))      # a wrong weighted degree is rejected


def test_singular_pipeline_on_a_calibration(tmp_path):
    """With Singular: the Groebner basis script on c4's localised ideal (run twice into the same prefix, so the
    removal of old outputs is exercised), then the final step here. The localisation script is not run."""
    from geocusp.singular_checks import find_singular
    exe = find_singular()
    if not exe:
        pytest.skip("Singular not found (PATH or GEOCUSP_SINGULAR)")
    ideal = tmp_path / "c4.txt"
    ideal.write_text("x*y*Dx+y^2*Dy-y*Dy+6*y-2,x*y*Dy+y^2*Dy-y*Dy+2*x+4*y-2,"
                     "x^2*Dx-2*x*y*Dy-3*y^2*Dy-x*Dx+3*y*Dy-12*y+4,"
                     "y^2*Dx*Dy-y^2*Dy^2-y*Dx*Dy+y*Dy^2+x*Dx+4*y*Dx-7*y*Dy-2*Dx+3*Dy-4")
    out = tmp_path / "c4"
    for _ in range(2):
        di.run_gb(str(ideal), str(out), "x,y,Dx,Dy", exe)
    gb = di.GB.load(out, ("x", "y"), ("Dx", "Dy"))
    assert gb.l0 == 4
    assert di.dimension(gb)["dim"] == 3
