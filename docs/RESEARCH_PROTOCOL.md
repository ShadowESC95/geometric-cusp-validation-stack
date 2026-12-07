# Research protocol

How results are produced and recorded here, and the gates the original
programme set itself.

## Working rules

1. **Criteria before the run.** A check states its pass criterion (a
   tolerance, an expected count, a sign) in the script or test before it is
   first run. A criterion is never loosened afterwards to make a result
   pass; if it turns out to be the wrong criterion, that is written down,
   and the failure stays in the record.
2. **Failures are kept.** Documents list what failed and why (for example a
   first construction that missed its criterion, a quadrature that was wrong
   below some regulator, a claim withdrawn on review).
3. **Prototype outside the repository.** New mathematics is tried outside
   the repository first and lands only if it survives its checks and a
   review; otherwise the repository is left untouched.
4. **Reviews.** Each new proof gets an internal review: an independent pass
   that re-derives and recomputes, and whose corrections are applied and
   recorded. "Reviewed" in this repository means that; no specialist has
   reviewed the work.
5. **Status labels.** Every statement is labelled: exact (computer algebra),
   written proof, computed (numerics with stated precision), argued
   (a scaling argument or sketch), or open.
6. **Provenance.** Record the source formula, conventions (coupling,
   orientation), the external data, the chart, the seed, the precision, the
   versions and the commit.

## The gates of the original programme

| Gate | Question | Status |
| --- | --- | --- |
| 0. Provenance | Are formulas, conventions and versions recorded? | In the documents and tests |
| 1. Amplituhedron support | Does the pushforward stay in the positive domain? | Sampler tested (sign-flip characterisation); a sandbox |
| 2. One-loop cusp geometry | Exact brackets; the blow-up $`y=\rho\eta`$, $`w=\rho`$ gives a simple pole and $`z=\eta z_0/x`$ | Done, exact |
| 3. Strict cusp | Is the strict line itself the logarithmic divisor? | No (zero radial residue); the weighted blow-up $`(1,1,2)`$ is, and its weights are derived |
| 4. Contour and linking | Is the $`z`$-image of a cycle around the deleted locus the contour? | Superseded: the edge statement derives the contour from the Lorentzian integral |
| 5. Two-loop collective geometry | Radial power and order dependence of iterated residues | Done, exact: $`\rho^{-4}`$; the orders give four values |
| 6. Cusp extraction | Does a geometrically defined period equal the established contour functional, with no fitted normalisation? | As numbers: yes. The double pole is $`4M[F]`$ for the benchmark weights and $`z^p`$ (proved), and the two cycles give the same functional on weights holomorphic on a strip with growth conditions (Theorem G). As chains: open (GATE_6_PROOF section 6) |
| 7. Continuum layer | A boundary PDE from the geometric source | Not pursued |
| 8. Quantum layer | Hamiltonian or open-system dynamics | Not pursued |
| 9. Phenomenological layer | Materials and particle codes | Not pursued |

Gate 6 is the one the GATE_6 documents are about.
[BENCHMARK_VALIDATION](BENCHMARK_VALIDATION.md) describes the test suite;
[GATE_6_PROOF](GATE_6_PROOF.md) the conditions for closing Gate 6 and what
is still open.
