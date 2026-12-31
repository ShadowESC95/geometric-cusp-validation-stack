# Benchmark validation

The suite has **901 pytest tests and 63 example groups**. This page says how
to run them, what output to expect, and what the benchmark checks establish.

## Reproduce

From the repository root, with Python 3.10 or later and GNU Make:

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[test]'
make test && make examples
```

**Expected output.** With every optional piece installed and a display
available, the last lines are

```text
898 passed, 3 skipped          (about 25 min as three parallel parts on four cores; about an hour in one)
PASS: all 63 example groups    (about three minutes)
```

The three skipped tests read the ancillary files of arXiv:1911.10174, which
are not distributed here; with `HKM_ANC` set to a local copy of that
directory they run. On a smaller installation more tests are skipped, each
for a stated reason (`pytest -rs` lists them):

| Skipped | Needs |
| --- | --- |
| 3 | the files of arXiv:1911.10174 (`HKM_ANC`) |
| 28 | python-flint (`pip install -e '.[rigorous]'`): the radius conditions of Proposition CH (6), Lemma H2′ in two interval engines (2), Arb enclosures of the Mellin–Barnes values (2), the exact linear algebra of the $`D`$-module integration (15), part 17's inequality in every embedding (2), and integration by parts over a finite field at $`\eta=0`$ (1) |
| 1 | JAX (`pip install -e '.[accel]'`): the Jacobian of the contour map against automatic differentiation |
| 1 | an extended `long double` (x86-64 Linux has one) |
| 1 | a display: building every page of Cusp Studio |
| 1 | Plotly (`pip install -e '.[render]'`): the interactive HTML version of every scene |
| up to 4 | ParaView, Blender, SALOME or FreeCAD: each draws or exports a small scene where it is installed |
| 14 | Singular (on the `PATH` or in `GEOCUSP_SINGULAR`): the normal-crossings resolution of the boundary, part 17's models over $`\mathbb Z`$ and its locus over $`\mathbb F_\ell`$, the Gröbner-basis step of the $`D`$-module integration on a calibration (`external/singular`), the normal crossings of $`\beta=0`$ with the boundary for Corollary D (three tests, `chain_tameness`), the maximum-likelihood degrees of part 15's E6 (`fibre_ml_degree.sing`), and $`h^3_c(X_H)`$ by $`D`$-module integration on the cone complement at five cases (`test_cone_integration.py`, also python-flint) |
| 1 | Macaulay2 with `CharacteristicClasses` (`M2` on the `PATH`): the Euler characteristics of part 15's E6 (`external/macaulay2/euler_strata.m2`) |

The run recorded above used Python 3.14.4, NumPy 2.5.4, SciPy 1.18.1, SymPy
1.14.0, mpmath 1.3.0, Matplotlib 3.11.2 and pytest 9.2.0
([CURRENT_SOFTWARE_SNAPSHOT](CURRENT_SOFTWARE_SNAPSHOT.md) has the rest). The
numerical examples carry explicit tolerances, and the scrambled quadrature
comparisons use fixed seeds. For a run record, keep the full commit ID, the
versions and the command output.

The [example guide](../examples/README.md) has each example's command and
derivation. `make full` runs the wider research campaign, with its own
dependencies and outputs.

## What the benchmark checks establish

| Check | Result | Scope |
| --- | --- | --- |
| One-loop geometry and orientation | The adjacent-propagator exceptional divisor carries the logarithmic residue. The generic unweighted strict-cusp blow-up gives zero. The weighted strict-cusp chart recovers a nonzero residue and a variable cross-ratio. | Exact in the stated charts and orientations. |
| Finite CD weight and contour | Independent quadrature reproduces the finite CD function on the tested sheet and the contour mean $`2\pi^2/3`$. The capped weighted cycle has oriented quotient factor $`+1`$. | The benchmark normalisation, derived from the definitions in [NORMALISATION](NORMALISATION.md) (`tests/test_normalisation.py`), gives $`\Gamma^{(1)}=4`$ and $`\Gamma^{(2)}=-4\pi^2/3`$. With the published $`F^{(2)}`$ the same rule gives $`\Gamma^{(3)}=44\pi^4/45`$. |
| Lorentzian prescription | Chart transport, energy residues, finite-frame integrals and regulator limits agree in the cases exercised by the suite. | The checks use the specified prescription, frame and limit paths. |
| Regulated complex cap | The fixed auxiliary lift has regulated poles in the lower region. The diagonal cap with $`R=0.06`$ has a uniform denominator gap for $`x\ge2500\epsilon`$ when $`0<\epsilon\le10^{-4}`$. | The bound applies to the diagonal product cap. The transverse rim has additional degeneracies. |
| Integrated one-meridian band | At $`t=y/x=1`$, the lower band has a nonzero counterclockwise coefficient per unit $`t`$, approximately $`-11.2420175678-7.4161239685i`$ times $`\epsilon`$. | Example 60 integrates over the auxiliary triangle and the full band in the scaled $`x`$ direction on this slice. |
| Lorentzian edge chain | On the edge segment the Lorentzian contour in the $`\log z`$ plane deforms to the unit circle; off the segment it is contractible. | Local statement: exact identities plus numerics at $`10^{-7}`$. See [GATE_6_CLOSURE](GATE_6_CLOSURE.md) for what is argued and what is proved. |
| Physical scale (PHYSICAL_SCALE) | The parts of highest transcendental weight of the QCD cusp through three loops, in $`g^2=N\alpha_s/(4\pi)`$, equal $`4,-4\pi^2/3,44\pi^4/45`$ exactly; the quark values for SU(3), $`n_f=5`$, are $`(5.333,36.84,239.2)`$; the electroweak Casimir of a lepton doublet agrees between two equations of Denner and Pozzorini; the massive-exchange triangle has $`\tfrac12\ln^2`$, half the double pole (its constant failed a registered tolerance). | Transcriptions of known results, checked against the known coefficients; the electroweak example is leading-log only and is not a check |

These checks compare numbers. The double pole $`4M[F]`$ is proved in
[GATE_6_CONTOUR](GATE_6_CONTOUR.md), [GATE_6_BOUNDS](GATE_6_BOUNDS.md) and
[CUSP_LOCAL_MODEL](CUSP_LOCAL_MODEL.md). The comparison of the geometric and
Lorentzian integration cycles as chains is in [GATE_6_GLOBAL](GATE_6_GLOBAL.md)
section 7 and, for spacelike diagonals, in [GATE_6_CHAIN](GATE_6_CHAIN.md). The first is still open in general; [GATE_6_PROOF](GATE_6_PROOF.md) section 6 lists
what remains. The reviews are internal; no specialist has reviewed the work.
