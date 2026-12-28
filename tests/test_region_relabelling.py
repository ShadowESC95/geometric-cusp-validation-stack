"""Lemma MP (GATE_6_GLOBAL section 7): the region (-,+) is the region (+,-) with the labels shifted by one and a
translation by q = p_4 of (+,-). Run 40's checks at small n; the shift the other way and no translation are the
negative controls."""
import numpy as np
import pytest

from geocusp import feynman_contour as fc


@pytest.mark.parametrize("angle,seed", [(1.1, 40), (0.3, 41), (2.8, 42)])
def test_contour_of_minus_plus_is_the_shifted_contour_of_plus_minus(angle, seed):
    A, B = fc.Contour(region="+-", angle=angle), fc.Contour(region="-+", angle=angle)
    q = A.p[3]
    assert np.array_equal(B.p, np.roll(A.p, 1, axis=0))
    assert np.allclose(B.x, np.roll(A.x, 1, axis=0) + q, atol=1e-15, rtol=0)
    assert B.s == A.t and B.t == A.s
    n = ctrl_a = ctrl_b = 0
    for y in fc.sample_points(A, 400, seed=seed):
        n += 1
        va = A.field(y)
        tol = 1e-12 * (1 + np.max(np.abs(va)))
        assert np.max(np.abs(B.field(y + q) - va)) <= tol
        Xa, _ = A.displaced_invariants(y)
        Xb, _ = B.displaced_invariants(y + q)
        for i in range(4):
            assert abs(Xb[(i + 1) % 4] - Xa[i]) <= 1e-12 * (1 + abs(Xa[i]))
        fa, fb = A.frame(1, y), B.frame(2, y + q)           # x_2 of (+,-) and x_3 of (-,+)
        for k in (2, 3, 4, 6):
            assert abs(fb[k] - fa[k]) <= 1e-12 * (1 + abs(fa[k]))
        assert np.max(np.abs(fb[5] - fa[5])) <= 1e-12 * (1 + np.max(np.abs(fa[5])))   # y_perp
        assert abs(fc.log_z_imaginary_part(A, Xa) + fc.log_z_imaginary_part(B, Xb)) <= 1e-6   # log z -> -log z
        ctrl_a += np.max(np.abs(B.field(y - q) - va)) > tol
        ctrl_b += np.max(np.abs(B.field(y) - va)) > tol
    assert ctrl_a >= n // 2 and ctrl_b >= n // 2
