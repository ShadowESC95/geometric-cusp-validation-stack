"""The normal-crossings resolution of the boundary of X (GATE_6_GLOBAL, Lemma C), with Singular.

Criteria fixed before the first run. The non-normal-crossing locus is the four edges and the point I (the first
prediction counted the cusps as separate components; they lie on the edges, so there are five). The resolution
(the cusps and I blown up, the edges with weights (1,1,1,2)) has normal crossings in all 31 charts, with exponents
2 eta - 1 on the divisors over the cusps and the edges and 3 - 2 eta over I. Controls: the unresolved model and the
point blow-up alone fail along the edges; an ordinary (unweighted) blow-up of the edge fails along a 3-dimensional
locus, so the weights are needed (a control added by the internal review).
Skipped without a Singular binary (GEOCUSP_SINGULAR, a path saved in Cusp Studio, or the PATH)."""
import pytest

from geocusp import singular_checks as sc

_run = sc.run

pytestmark = pytest.mark.skipif(sc.find_singular() is None, reason="needs Singular (PATH or GEOCUSP_SINGULAR)")


def test_non_normal_crossing_locus_is_the_edges_and_one_point():
    res = _run("boundary_nonsnc.sing")
    assert res == ["square 1: 5 components, 4 lines, 1 points", "square 2: 5 components, 4 lines, 1 points"]


def test_resolution_has_normal_crossings_and_non_resonant_exponents():
    res = _run("boundary_resolution.sing")
    assert res[-1] == "total: 31 charts with normal crossings, 0 without"
    for line in res:
        if line.startswith("cusp") or line.startswith("edge at infinity"):
            assert ": 1;" in line
            assert all(part.strip().endswith("2 eta + 0 p + -1") for part in line.split(";")[1:])
        if line.startswith("I chart"):
            assert line.endswith("E(I) -2 eta + 3") and ": 1;" in line
    controls = [line for line in res if line.startswith("control")]
    assert len(controls) == 3
    assert controls[0].endswith("dim of bad locus 1") and controls[1].endswith("dim of bad locus 1")
    assert controls[2].startswith("control ordinary edge blow-up") and controls[2].endswith("dim of bad locus 3")
