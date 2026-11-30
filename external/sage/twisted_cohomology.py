"""Twisted cohomology of the resolved cusp-local model, from the Aomoto complex (Sage).

    uv venv --python 3.12 venv_sage
    uv pip install --python venv_sage/bin/python passagemath-combinat passagemath-modules passagemath-polyhedra
    venv_sage/bin/python external/sage/twisted_cohomology.py

(or any Sage installation: `sage -python external/sage/twisted_cohomology.py`).

docs/GATE_6_GLOBAL.md section 7. In the coordinates (beta, y, x) the polar and twisting divisors of
the model are the six planes beta = 0, 1; y = 0, -1; x = 0, 1, and for F = z^p the regulated form is
a product of powers of those six linear functions. For generic exponents the cohomology of the
complement with coefficients in the rank-one local system of the form is the cohomology of the
Orlik-Solomon algebra with the differential omega ^ . , omega = sum a_H e_H
(Esnault-Schechtman-Viehweg). Sage needs a central arrangement, so the computation is done on the
cone, whose complement is (the affine complement) x C^*.

Output with passagemath 10.8.14:

    characteristic polynomial: x^3 - 6*x^2 + 12*x - 8   Poincare polynomial: 8*x^3 + 12*x^2 + 6*x + 1
    graded dimensions of the cone: [1, 7, 18, 20, 8]  ranks of omega^: [1, 6, 12, 7]
    Aomoto cohomology of the cone, degrees 0..4: [0, 0, 0, 1, 1]

so the affine complement has twisted cohomology of dimension 1 in degree 3 and 0 below: up to a
factor there is one twisted cycle in the resolved model.
"""
from sage.all__sagemath_polyhedra import *
from sage.all__sagemath_combinat import *
from sage.all__sagemath_modules import *
from sage.geometry.hyperplane_arrangement.arrangement import HyperplaneArrangements
from sage.rings.rational_field import QQ
from sage.matrix.constructor import matrix

H = HyperplaneArrangements(QQ, names=("b", "y", "x"))
b, y, x = H.gens()
A = H(b, b - 1, y, y + 1, x, x - 1)
print("arrangement:", A)
print("characteristic polynomial:", A.characteristic_polynomial(), "  Poincare polynomial:", A.poincare_polynomial())
C = A.cone()                                         # central arrangement in C^4: one more plane, at infinity
planes = list(C.hyperplanes())
print("cone:", len(planes), "planes;  Poincare polynomial of the cone:", C.poincare_polynomial())
print("planes of the cone:", planes)
OS = C.orlik_solomon_algebra(QQ)
gens = OS.algebra_generators()
keys = sorted(gens.keys())
eta, p = QQ(3) / 10, QQ(1) / 5                       # generic exponents
exponent = {(0, 1, 0, 0): eta, (-1, 1, 0, 0): eta - p, (0, 0, 1, 0): eta, (1, 0, 1, 0): -1 - p,
            (0, 0, 0, 1): -p, (-1, 0, 0, 1): eta}     # normals in the order (t, b, y, x): b, b - t, y, y + t, x, x - t
# these are the exponents of U in Psi^* Omega = -U dlog(beta) ^ dlog(y) ^ dlog(x): integer shifts of the form's
weights = [exponent.get(tuple(h.A())) for h in planes]
missing = [k for k, w in enumerate(weights) if w is None]
assert len(missing) == 1, (missing, [tuple(h.A()) for h in planes])
weights[missing[0]] = -sum(w for w in weights if w is not None)      # the plane at infinity: weights sum to zero
print("weights:", weights)
# non-resonance: no weight, and no sum over a dense edge at infinity, is an integer
wt = {tuple(h.A()): w for h, w in zip(planes, weights)}
group = {"b": [(0, 1, 0, 0), (-1, 1, 0, 0)], "y": [(0, 0, 1, 0), (1, 0, 1, 0)], "x": [(0, 0, 0, 1), (-1, 0, 0, 1)]}
for names in ("b", "y", "x", "by", "bx", "yx"):
    assert (wt[(1, 0, 0, 0)] + sum(wt[n] for g in names for n in group[g])).denominator() != 1
assert all(w.denominator() != 1 for w in weights)
omega = sum(w * gens[k] for k, w in zip(keys, weights))
basis = {}
for key in OS.basis().keys():
    basis.setdefault(len(key), []).append(key)
top = max(basis)
dims = [len(basis[d]) for d in range(top + 1)]
ranks = []
for d in range(top):
    rows = []
    for key in basis[d]:
        coefficients = (omega * OS.basis()[key]).monomial_coefficients()
        rows.append([coefficients.get(k, 0) for k in basis[d + 1]])
    ranks.append(matrix(QQ, rows).rank())
cohomology = [dims[0] - ranks[0]] + [dims[d] - ranks[d - 1] - ranks[d] for d in range(1, top)] + [dims[top] - ranks[top - 1]]
print("graded dimensions of the cone:", dims, " ranks of omega^:", ranks)
print("Aomoto cohomology of the cone, degrees 0..%d:" % top, cohomology)
print("the complement of the cone is (affine complement) x C^*, so the affine complement has twisted cohomology of dimension",
      cohomology[top], "in degree 3 and 0 below")
