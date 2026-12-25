"""Euler characteristics of the Baikov strata (GATE_6_PROOF part 15, E6; run 35).

Criteria fixed before the runs they repeat:
- on the fibre Q_c = {G = c} cap (C*)^4 at (s, t) = (1, 3), the exponent vector u1 has 7 critical points at
  c = 7/3 (chi = -7), 6 at the critical value c = 3/4 (chi = -6) and 3 at c = 0 (chi(Q) = -3), by sympy
  (about five minutes on a loaded machine; three lex Groebner bases);
- with Singular (external/singular/fibre_ml_degree.sing), at all four points: u1 gives 7 at the two generic c, 6 at
  the three nonzero critical values, 3 at c = 0 and 3 on U_B; the special vector u0 gives 5, 4, 3 and 3, as recorded;
- with Macaulay2 (external/macaulay2/euler_strata.m2, over ZZ/32749): chi(Xbar) 6, chi(X_T) 3, chi(X_Y) 0,
  chi(X_H) -3, chi(Y) 0, chi(H_Y) 3, chi(Q) -3 and chi(Q_t) -7, -6, -3 as above, at all four points.
The Singular and Macaulay2 tests are skipped without the program (or, for Macaulay2, its CharacteristicClasses
package)."""
import re
import shutil
import subprocess
from pathlib import Path

import pytest
import sympy as sp

from geocusp import singular_checks
from geocusp import twisted_basis as tb

ROOT = Path(__file__).resolve().parents[1]
POINTS = ["1,3", "-1,-3", "-11/10,-29/10", "2,5"]
GENERIC = ["7/3", "-5/11"]


def test_fibre_critical_count():
    u1 = [-7, -31, -14, 6]
    s, t = sp.Integer(1), sp.Integer(3)
    assert tb.fibre_critical_count(u1, sp.Rational(7, 3), s, t) == 7
    assert tb.fibre_critical_count(u1, sp.Rational(3, 4), s, t) == 6     # s^2 t (s+t)/16, a critical value
    assert tb.fibre_critical_count(u1, sp.Integer(0), s, t) == 3


@pytest.mark.skipif(not singular_checks.find_singular(), reason="Singular not found")
def test_fibre_ml_degree_singular():
    lines = singular_checks.run("fibre_ml_degree.sing")
    rows = [re.fullmatch(r"B (\S+) (u[01]) (\S+) mldeg (\d+) dim 0", line) for line in lines]
    assert all(rows) and len(rows) == 4 * 2 * 7
    for key in POINTS:
        for vec, generic, critical in (("u1", 7, 6), ("u0", 5, 4)):
            got = {m.group(3): int(m.group(4)) for m in rows if m.group(1) == key and m.group(2) == vec}
            assert len(got) == 7
            for c, n in got.items():
                if c.startswith("t="):
                    want = generic if c[2:] in GENERIC else 3 if c == "t=0" else critical
                else:
                    want = 3                                          # U_B
                assert n == want, (key, vec, c, n)


@pytest.mark.skipif(not shutil.which("M2"), reason="Macaulay2 not found")
def test_euler_strata_macaulay2():
    run = subprocess.run(["M2", "--script", str(ROOT / "external" / "macaulay2" / "euler_strata.m2")],
                         capture_output=True, text=True, timeout=3600)
    if run.returncode != 0 and "CharacteristicClasses" in run.stdout + run.stderr:
        pytest.skip("the Macaulay2 package CharacteristicClasses is not available")
    lines = [line[len("RESULT "):] for line in run.stdout.splitlines() if line.startswith("RESULT ")]
    assert lines[:2] == ["control quadric P5 6", "control P4 5"]
    for key in POINTS:
        assert f"A {key} chi(Xbar) 6 chi(X_T) 3 chi(X_Y) 0 chi(X_H) -3" in lines
        assert f"A {key} chi(Y) 0 chi(H_Y) 3 chi(Q) -3" in lines
        fib = [line for line in lines if line.startswith(f"A {key} t=")]
        assert len(fib) == 6
        for line in fib:
            c = line.split()[2][2:]
            want = -7 if c in GENERIC else -3 if c == "0" else -6
            assert line.endswith(f"chi(Q_t) {want}"), line
