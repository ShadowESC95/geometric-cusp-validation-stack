# Singular scripts

| Script | What it computes |
| --- | --- |
| `boundary_nonsnc.sing` | Where the boundary of the complement $`X`$ (GATE_6_GLOBAL, Theorem L) fails to have normal crossings, on the quadric that compactifies the $`D`$-dimensional space, for two light-like squares with rational vertices |
| `boundary_resolution.sing` | A resolution of that boundary, chart by chart: normal crossings in every chart, the exponent of each exceptional divisor, and three controls that must fail |
| `fibre_ml_degree.sing` | Maximum-likelihood degrees of the fibres $`\{G=t\}`$ of the torus and of $`U_B`$ (GATE_6_PROOF part 15, E6): the Euler characteristics $`-7`$, $`-6`$ at the critical values and $`-3`$ at $`t=0`$, at four points |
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

## The dimension of $`H^4`$ at $`\eta=0`$ ($`D`$-module integration)

GATE_6_PROOF, part 16 (Proposition N), computes $`\dim H^4(0)=5`$ at
$`(s,t,p)=(-1,-3,\tfrac14)`$. `geocusp.dmodule_integration` does it in four
steps: the first three use Singular's `dmodloc.lib` and `dmodapp.lib`, the last
is exact linear algebra with python-flint.

| File in `dmodule/` | What it is |
| --- | --- |
| `localised_s-1_t-3_p1_4_eta0.txt` | The localised ideal (step 2) at $`(s,t,p,\eta)=(-1,-3,\tfrac14,0)`$, the point of Proposition N |
| `localised_s-1_t-2_p1_3_eta1_3.txt` | The same at $`(-1,-2,\tfrac13,\tfrac13)`$, a control with dimension 3 (Proposition K) |

```bash
export GEOCUSP_SINGULAR=$SING                 # or Singular on the PATH
# 1-2. the operators and the localisation (about 5 to 10 hours; skip it with the files above)
PYTHONPATH=src python -m geocusp.dmodule_integration operators -1 -3 1/4 0 run/eta0
$SING -q run/eta0.loc.sing                    # writes run/eta0.Jl.txt
# 3. Groebner basis, weighted degrees and l0 (about 20 minutes on one core)
PYTHONPATH=src python -m geocusp.dmodule_integration gb external/singular/dmodule/localised_s-1_t-3_p1_4_eta0.txt run/eta0
# 4. ranks at three primes, kernel lifted to Q and checked exactly (about 2 hours per prime, 15 minutes for the check)
PYTHONPATH=src python -m geocusp.dmodule_integration dim run/eta0 --lower 5
# or the three primes in parallel, then the check:
#   for P in 2305843009213693951 4611686018427387847 4611686018427387817; do
#     PYTHONPATH=src python -m geocusp.dmodule_integration dim run/eta0 --lower 5 --prime $P &  done; wait
#   PYTHONPATH=src python -m geocusp.dmodule_integration lift run/eta0
```

The last command prints `dim_p` at each prime (an upper bound on the dimension
over $`\mathbb Q`$) and, when the kernel lifts, the number of nonzero products in
the exact check (0 proves the lower bound). At $`\eta=0`$ it gives
`dim_p [5, 5, 5], nonzero_products 0, dim 5`. The control file gives 3 in
about 20 minutes. `--prime P` runs and saves one prime, so the three can run in
parallel, and `lift` then does the exact check. Step 2's `Dlocalization` and step 3
are Singular's own algorithms; only the final step of `integralModule` is
replaced, because at $`\eta=0`$ it builds 421 353 products in the Weyl algebra
and a module Gröbner basis over $`\mathbb Q`$, and did not finish in two days.
`tests/test_dmodule_integration.py` checks the final step on three
calibrations and, with Singular, step 3 on one of them.

### Three variables: $`h^3_c(X_H)`$ (part 15, run 36)

The same steps on $`U'=\{x_1x_2x_3g\ne0\}\subset\mathbb C^3`$, with
$`g=16G_2(x_1,x_2,x_3,1)`$, give $`h^3_c(X_H)`$. Each takes seconds, so no ideal
is shipped:

```bash
PYTHONPATH=src python -m geocusp.dmodule_integration cone -1 -3 1/4 run/xh   # --inverse for 1/u'
$SING -q run/xh.loc.sing                                                     # writes run/xh.Jl.txt
PYTHONPATH=src python -m geocusp.dmodule_integration gb run/xh.Jl.txt run/xh --nvars 3
PYTHONPATH=src python -m geocusp.dmodule_integration dim run/xh --nvars 3 --lower 3
```

The last prints `dim_p [4, 4, 4], nonzero_products 0, dim 4`.
`tests/test_cone_integration.py` runs it at $`(s,t,p)=(-1,-3,\tfrac14)`$, for
$`1/u'`$ there and at $`(-1,-2,\tfrac14)`$ (4 each), and at two controls (3
each).
