# Extended research suite

The experiments of the wider campaign and how to run them. Sections B, C, D
and I feed the cusp calculation; the others (A, E, F, G, H) are separate
sandboxes with no derived link to the cusp results or to each other (see
[ARCHITECTURE](ARCHITECTURE.md)). Each section names what would count as a
failure. `make full` runs the campaign.

## A. Positive Grassmannian / amplituhedron support

For the support equation proposed in the wider programme

```math
\Omega^{(k,n)}\sim \int \frac{d^{k\times n}C}{\mathrm{Vol}[GL(k)]}
\,\delta^{(4k)}(Y-CZ)\,I(C),
```

the simulation samples a gauge-fixed positive chart, forms $`Y=CZ`$, computes Plücker coordinates and visualizes the pushforward support.

Run:

```bash
PYTHONPATH=src python scripts/run_amplituhedron_sweep.py --samples 10000
```

Primary failure conditions: negative ordered minors, pushforward inconsistencies, chart-dependent support pathologies, or boundary behavior that cannot be reproduced across independent charts.

## B. Exact one-loop geometry

The code evaluates the momentum-twistor brackets, canonical $`d\log`$ form, adjacent-propagator blow-up, strict-cusp blow-up, cross-ratio map and complex linking path.

```bash
PYTHONPATH=src python -m geocusp.one_loop_cli --contour-points 4096
```

Important outputs include the exceptional divisor residue, strict-cusp radial residue and winding of the induced $`z`$-path.

## C. Two-loop collective singularity

The code uses the explicit two-loop negative-geometry integrand, derives the collective radial scaling, scans all residue orderings, and compares exact symbolic scaling with numerical/JAX scaling.

```bash
PYTHONPATH=src python -m geocusp.two_loop_cli --mode all
PYTHONPATH=src python scripts/run_jax_scaling.py
```

The two-loop test is specifically designed to detect an invalid assumption of independent one-loop residue factorization.

## D. Established cusp benchmark

The benchmark separates the normalized finite function and the insertion-normalized function before applying the contour functional. This prevents an accidental sign or $`g^2`$ convention change from being mistaken for a physical result.

```bash
PYTHONPATH=src python scripts/run_benchmark.py
```

## E. Matrix substrate

A Langevin probe of a small bosonic Yang–Mills matrix integral, for commutator density, eigenvalue spectrum and autocorrelation diagnostics. It has no fermions and is not the IKKT model; it explores the matrix substrate and proves nothing about an emergent dictionary.

```bash
PYTHONPATH=src python -m geocusp.matrix_cli --N 12 --D 4 --g 0.7 --steps 10000 --thermalization 2000
```

## F. Continuum boundary / entropy probe

A reduced source-driven equation is exposed to FEniCSx/Firedrake/deal.II/FiPy/COMSOL. The local Python proxy provides a reference solution and convergence target; external backends provide independent numerical implementations.

## G. Quantum boundary probes

Kwant and QuTiP adapters are intentionally downstream. Their input Hamiltonians/dissipators must be replaced by the actual boundary dictionary before any physical claim is made.

## H. Microscopic and phenomenological probes

VASP, Geant4, Meep and OpenFOAM are downstream validators for specific derived constitutive/particle/transport maps. They are not used to retrofit the geometric conjecture.

## I. Certification

In use for the cusp calculation: python-flint (Arb) for the radius conditions of Proposition CH and for certified enclosures of the Mellin–Barnes values, mpmath's interval arithmetic for the certificate and the phase bound, pySecDec for the regulated box (a derived parameter integral, `external/pysecdec`), and Sage (passagemath) for the twisted cohomology of the resolved cusp-local model (`external/sage`). Singular checks the resolutions, which are done with SymPy, and Macaulay2 the Euler characteristics of the strata; Julia counts critical points. SOFTWARE_MATRIX has the list.
