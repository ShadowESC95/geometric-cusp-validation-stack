# Singular scripts

| Script | What it computes |
| --- | --- |
| `boundary_nonsnc.sing` | Where the boundary of the complement $`X`$ (GATE_6_GLOBAL, Theorem L) fails to have normal crossings, on the quadric that compactifies the $`D`$-dimensional space, for two light-like squares with rational vertices |
| `boundary_resolution.sing` | A resolution of that boundary, chart by chart: normal crossings in every chart, the exponent of each exceptional divisor, and three controls that must fail |
| `cusp_ideal.sing` | An early placeholder from the wider campaign |

GATE_6_GLOBAL, Lemma C, has the statements and the results.

## Running them

Any Singular 4 works. Without root access, the wheel of passagemath ships one:

```bash
uv venv --python 3.12 venv_sage
uv pip install --python venv_sage/bin/python passagemath-singular
SING=venv_sage/lib/python3.12/site-packages/sage_wheels/bin/Singular
export SINGULARPATH=venv_sage/lib/python3.12/site-packages/sage_wheels/share/singular/LIB
$SING -q external/singular/boundary_nonsnc.sing
$SING -q external/singular/boundary_resolution.sing
```

With the system package (`sudo apt install singular`), call `Singular -q …` directly.
`PYTHONPATH=src python -m geocusp.solver boundary` (or `make boundary`) runs both
and checks the results against the criteria of the test; it finds Singular as
the test does, and also through a path saved in Cusp Studio.
`tests/test_boundary_resolution.py` runs both when it finds Singular on the
`PATH` or in `GEOCUSP_SINGULAR`, and is skipped otherwise.

Each script prints lines that begin with `RESULT`; the rest is Singular's own
output.
