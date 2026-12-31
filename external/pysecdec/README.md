# pySecDec: the regulated box by sector decomposition

pySecDec evaluates dimensionally regulated parameter integrals as Laurent
series in the regulator. It is used here as an outside check on the
regulated integral of `docs/GATE_6_CONTOUR.md` Proposition 8, by a method
that shares nothing with the Mellin–Barnes form: the massless box with
propagator powers `(1+p, 1-p, 1+p, 1-p)` in `D = 4 - 2 eps`, `eps = -eta`.

It is not a dependency of this package and is not exercised by the test
suite. It needs a C++ compiler; generating and compiling one integral takes
a few minutes.

```bash
pip install pySecDec
python external/pysecdec/box_laurent.py generate box_p0 0
python external/pysecdec/box_laurent.py generate box_p15 1/5
python external/pysecdec/box_laurent.py generate box_p0c 0 deform
PYTHONPATH=src python external/pysecdec/box_laurent.py compare box_p0 0
PYTHONPATH=src python external/pysecdec/box_laurent.py compare box_p15 1/5
PYTHONPATH=src python external/pysecdec/box_laurent.py compare box_p0c 0 -1.0928077571488455 2.9071922428511545
PYTHONPATH=src python external/pysecdec/box_laurent.py compare box_p0c 0 1.0928077571488455 -2.9071922428511545
```

## What is compared

With `P = P_-2/eps^2 + P_-1/eps + P_0` from pySecDec and `N_eta(p; s/t)` the
Mellin–Barnes function of `docs/GATE_6_BOUNDS.md`,

    (-t + i0)^eta N_eta(p; s/t) = s t (s/t)^p (P_-2 - eta P_-1 + eta^2 P_0 + ...).

The left side is expanded with `lorentzian_edges.box_continued`, which is
analytic through `eta = 0`. The leading coefficient must be the double pole
`4 sin(pi p)/(pi p)`.

## Results (pySecDec 1.6.6, |s| = 1.0928, |t| = 2.9072)

| Region, p | Coefficient | pySecDec | Its error estimate | Proved | Difference |
| --- | --- | --- | --- | --- | --- |
| s, t < 0, p = 0 | double pole | 4.0000000000 | 2e-16 | 4 | 3e-27 |
| | single pole | 4.6207387769 | 4e-11 | 4.6207387769 | 2e-11 |
| | finite part | -10.9692390934 | 3e-10 | -10.9692390934 | 3e-11 |
| s, t < 0, p = 1/5 | double pole | 3.7419571352 | 8e-17 | 3.7419571352 | 4e-16 |
| | single pole | 4.5090331307 | 4e-11 | 4.5090331307 | 1e-11 |
| | finite part | -10.8741132238 | 2e-10 | -10.8741132238 | 6e-11 |
| t > 0, p = 0 | double pole | 4.0000000000 | 4e-16 | 4 | 3e-16 |
| | single pole | 4.6207387783 - 6.2831853081i | 3e-9 | 4.6207387769 - 6.2831853072i | 2e-9 |
| | finite part | -10.9692390856 - 4.1843876178i | 1e-8 | -10.9692390934 - 4.1843876174i | 8e-9 |
| s > 0, p = 0 | double pole | 4.0000000000 | 4e-16 | 4 | 9e-16 |
| | single pole | 4.6207387761 - 6.2831853087i | 5e-9 | 4.6207387769 - 6.2831853072i | 2e-9 |
| | finite part | -10.9692390962 - 10.3320913724i | 2e-8 | -10.9692390934 - 10.3320913781i | 6e-9 |

Every difference is within pySecDec's own error estimate, except two of
the double poles, which differ by 1e-15, the rounding of double precision.

## The convention with a timelike diagonal

pySecDec gives the invariants `+i delta` (momentum space). The documents
give `x^2` the prescription `-i0` (position space). For real `p` the two
results are complex conjugates, and the table above is in pySecDec's
convention. In the convention of the documents the left side is

    |t|^eta N_eta(p; |s/t| e^(i pi))                    for s > 0,
    |t|^eta e^(i pi eta) N_eta(p; |s/t| e^(-i pi))      for t > 0.

The two timelike regions agree in the double and the single pole and differ
in the finite part by `2 pi i log|s/t|`. An earlier version of
`GATE_6_BOUNDS` had the first expression for both regions; a review
corrected it, and pySecDec confirms the correction (finite part
`-4.18439i` for `t > 0`, not `-10.33209i`).

## The single pole in closed form

`docs/GATE_6_BOUNDS.md`, Corollary M', gives the coefficient of `eta` in `N_eta(p; s/t)` as
`(sin(pi p)/(pi p)) * 2 (log(s/t) - psi(1+p) - psi(1-p))`. With the factor `|t|^eta` of the table
this is `4.6207387769` at `p = 0` and `4.5090331307` at `p = 1/5`, the values pySecDec found, and
`4.6207387769 - 6.2831853072i` with a timelike diagonal (in pySecDec's convention). So the single
pole of the box found by sector decomposition confirms that closed form. `tests/test_single_pole.py`
compares the numbers of the table with it.

pySecDec was also tried on the three-dimensional cube integral of an edge piece
(`docs/CUSP_LOCAL_MODEL.md` section 11.1) with both decomposition methods. It stops with "an
additional regulator is needed", so there is no outside check of a single edge piece: only of
their sum, the box.

## What it does not check

The contour, the certificate, or anything in position space: only the
parametric integral and its continuation. Weights other than powers are not
compared, and with a timelike diagonal only `p = 0` was run.

## Different exponents on the four edges

`box_edge_exponents.py` tests Lemma E1 (`docs/NORMALISATION.md` section 7): the coefficient of `1/eps^2` when the powers are
`1 +- p + c_i eta`. At `(s,t) = (-1.0928,-2.9072)` and `(-2.3,-0.7)`, with the factor `s t (s/t)^p` included:

| Case | Edge exponents | pySecDec | Lemma E1 |
| --- | --- | --- | --- |
| A | all 2 eta | 1.0000000000 | 1 |
| B | all 3 eta | 0.4444444444 | 4/9 |
| C | four different ones | 2.0000000000 | 2 |
| D | all 2 eta, p = 1/5 | 0.9354892838 | sin(pi/5)/(pi/5) |

The numbers are the same at both squares. With every exponent equal to `eta` the prediction would be off by 100 to 800 per cent. The first build
failed to compile: with powers that depend on `eps` the package needs `enforce_complex=True`.
