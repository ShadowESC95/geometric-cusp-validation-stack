"""h^3_c(X_H) by D-module integration on the cone complement (GATE_6_PROOF part 15, run 36; dmodule_integration).

Criteria fixed before run 36 (cases A, B, C, K) and review 27 (A0): the top integration module of u' =
x^b g^a on {x1 x2 x3 g != 0}, g = 16 G_2(x, 1), has dimension
- 4 at (s,t,p) = (-1,-3,1/4) (A), for 1/u' there (B), and at (-1,-2,1/4) (C);
- 3 for the control K (b = (-1/5, -2/7, -3/11), a = -1/3: chosen non-resonant, not certified) and for A0 (a = 0,
  b as in A: 3 by excision and part 14, step 4).
Each from the operators: Singular's localisation and Groebner basis, then the rank at three primes and the exact
kernel check (python-flint). Without Singular or python-flint only the operators are checked.
"""
from fractions import Fraction

import pytest
import sympy as sp

from geocusp import dmodule_integration as di

A = ("-1", "-3", *di.cone_exponents("1/4"))
CASES = {
    "A": (A, 4),
    "B": (("-1", "-3", *di.cone_exponents("1/4", inverse=True)), 4),
    "C": (("-1", "-2", *di.cone_exponents("1/4")), 4),
    "K": (("-1", "-3", [Fraction(-1, 5), Fraction(-2, 7), Fraction(-3, 11)], Fraction(-1, 3)), 3),
    "A0": (("-1", "-3", A[2], Fraction(0)), 3),
}


def test_cone_operators_annihilate():
    """At case A every operator kills u'; with a wrong b_1 they do not all; g vanishes doubly at (1, 1, 1)."""
    q = Fraction
    assert di.cone_exponents("1/4") == ([q(-5, 4), q(-3, 4), q(-5, 4)], q(-1, 2))
    assert di.cone_exponents("1/4", inverse=True) == ([q(5, 4), q(3, 4), q(5, 4)], q(1, 2))
    s, t, b, a = A
    g, ops = di.cone_operators(s, t, b, a)
    x, D = sp.symbols("x1:4"), sp.symbols("D1:4")
    gx = sp.sympify(g.replace("^", "**"), locals=dict(zip(map(str, x), x)))
    assert gx.subs({xi: 1 for xi in x}) == 0 and all(sp.diff(gx, xi).subs({xj: 1 for xj in x}) == 0 for xi in x)
    names = {**dict(zip(map(str, x), x)), **dict(zip(map(str, D), D))}
    for wrong, bb in ((False, b), (True, [b[0] + Fraction(1, 2), b[1], b[2]])):
        lu = [sp.nsimplify(a) * sp.diff(gx, xi) / gx + sp.nsimplify(bi) / xi for xi, bi in zip(x, bb)]
        vals = []
        for op in ops:
            e = sp.expand(sp.sympify(op.replace("^", "**"), locals=names))
            vals.append(sp.simplify(sum(e.coeff(d) * l for d, l in zip(D, lu)) + e.subs({d: 0 for d in D})))
        assert all(v == 0 for v in vals) != wrong
    assert len(ops) == 6


@pytest.mark.parametrize("name", list(CASES))
def test_cone_dimension_singular(name, tmp_path):
    pytest.importorskip("flint")
    from geocusp.singular_checks import find_singular
    exe = find_singular()
    if not exe:
        pytest.skip("Singular not found (PATH or GEOCUSP_SINGULAR)")
    (s, t, b, a), want = CASES[name]
    g, ops = di.cone_operators(s, t, b, a)
    out = tmp_path / name
    di.run_singular(di.localise_script(g, ops, f"{out}.Jl.txt", f"{out}.loc.log", *di.VARS3), tmp_path / "loc.sing", exe)
    di.run_gb(f"{out}.Jl.txt", str(out), ",".join(di.VARS3[0] + di.VARS3[1]), exe)
    gb = di.GB.load(str(out), *di.VARS3)
    res = di.dimension(gb, lower=3)
    assert res["dim_p"] == [want] * 3 and res["kernel_lifted"] and res["nonzero_products"] == 0
    assert res["dim"] == want
    if name == "A":   # the same basis read as four-variable (--nvars left off) is refused, not given a dimension
        with pytest.raises(SystemExit, match="nvars"):
            di.main(["dim", str(out)])
