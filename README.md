# Geometric Cusp Validation Stack

A symbolic and numerical study of the four-point cusp geometry of the loop
amplituhedron in planar N=4 super Yang–Mills: blow-ups and residues of the
canonical form, the two-loop logarithm integrand, and the contour that
extracts the cusp anomalous dimension.

It has two main results.

- **The Lorentzian origin of the contour.** At a light-like edge the real
  integration region, with the Feynman prescription, maps to a path between
  the two lips of $`z=-1`$; the unit circle is one representative.
- **The four-cusp decomposition.** The double pole of the integral is a sum
  of four terms, one per cusp (proved for its Feynman-parameter form). Each
  term is a triangle with two light-like sides, and is derived from the
  real Lorentzian domain as an iterated integral: it is supported on the
  edge segment, and it factorises into the position along the edge, the
  collinear scale and the path between the lips.

Together they explain the known contour rule and give two proofs of it for
the three benchmark weights. One is in position space, for the Feynman
integral defined as the limit of the real integral with
$`-i\varepsilon`$: first for spacelike diagonals, and since extended to
a timelike diagonal. The other covers all three kinematic regions and is
conditional on a computer-verified certificate. Both apply as well to
the published three-loop weight, whose analytic hypotheses are proved
here by an exact computation. The conditions are listed under
[Scope and limits](#scope-and-limits).

- **656 tests** and **63 worked example groups**, all passing
- Core dependencies: NumPy, SciPy, SymPy, mpmath; optional: JAX and python-flint for three of the tests, pySecDec for an outside check
- MIT licensed

## Contents

- [Status at a glance](#status-at-a-glance)
- [Quick start](#quick-start)
- [What is computed](#what-is-computed)
- [The contour result](#the-contour-result)
- [The four-cusp decomposition](#the-four-cusp-decomposition)
- [Solver](#solver)
- [Documentation](#documentation)
- [Repository layout](#repository-layout)
- [Scope and limits](#scope-and-limits)
- [Other components](#other-components)
- [Citation and licence](#citation-and-licence)

## Status at a glance

Here and in the documents, "reviewed" and "independently checked" mean internal reviews; no specialist has reviewed this work (last row of the table). Checks marked as set before the run had their pass criteria written down before the computation.

| Result | Status |
| --- | --- |
| One-loop chart, brackets and canonical form | Exact (computer algebra) |
| Blow-up residues at the cusp, ordinary and weighted | Exact |
| Where the weights $`(1,1,2)`$ come from: the divisors with a log pole and $`z`$ as a coordinate are those of the tie plane $`w_d=w_b+w_c`$, and the real structure selects $`(1,1,2)`$ among them | Exact (computer algebra) at a generic point of the edge and at the cusp corner (a smooth fan, symmetric under the real structure, normal crossings in all 20 charts); expectations fixed before the run, one of them (symmetry) met only with a changed order of subdivision |
| Two-loop integrand: scaling and order dependence of residues | Exact |
| Two-loop integrand derived from the inequalities of its region | Exact (re-derivation of a published form) |
| Residue recursion for that form: coordinates to zero or infinity in every order, and the quadric, to every depth | Exact: 10 080 and 29 920 residues compared with the forms of the faces from their inequalities, no mismatch |
| The two-loop region as a positive geometry in the strict sense | Falsified: one chain of residues gives 2, not $`\pm1`$. The form is a signed sum over pieces, as expected for the logarithm of the amplitude |
| Sampler tested by the sign-flip characterisation, $`k=1,2`$ | Passes; agrees with linear programming at $`k=1`$ |
| Cusp coefficients $`\Gamma^{(1)}, \Gamma^{(2)}, \Gamma^{(3)}`$ from the contour rule | Reproduced from published weights |
| Lorentzian edge chain equals the unit-circle mean | Computed to $`10^{-8}`$ in every case tested |
| Two-loop weight is regular at $`z=-1`$ | Proved |
| Explicit integration contour, all kinematic regions | Constructed; conditions verified in interval arithmetic for every light-like square |
| Regulated integral of $`z^p`$ equals the Mellin–Barnes form | Written proof, for $`\vert\operatorname{Re}p\vert`$ below the regulator |
| Double pole equals $`4M[F]`$ for the weights $`\bar F^{(0)},\bar F^{(1)},\bar F^{(2)}`$ | Written proof, at every square where the certificate passes; the certificate is verified in interval arithmetic for every light-like square, with constants scaled with the square near the degenerate ones |
| A uniform (Coulomb-branch) mass gives the same leading coefficient, half the double pole, for $`z^p`$ | Mellin–Barnes lemma; direct quadrature within the pre-set bound in 16 cases; known in substance (Alday–Henn–Plefka–Schuster); one loop only |
| Which weights the unit-circle rule needs: poles in two quarter strips of $`\vert\operatorname{Im}\log z\vert<\pi`$ add or subtract their residue, other sheets do not enter | Pre-set negative control on the collinear coefficient, 21 cases; the full double pole for such weights not computed |
| Cusp-local model: a light-like triangle, double pole $`\sin\pi p/(\pi p)`$ | Exact closed form |
| Double pole is the sum of the four cusp-local models, without Mellin–Barnes | Written proof (parametric integral). All three regions; independently checked |
| Exact formula for the cusp-local model of a general weight: $`F`$ on the path between the lips of $`z=-1`$, smeared over width $`\eta`$ | Written proof for the model defined through its parametric form; independently checked |
| Cusp-local model derived from the Lorentzian domain: support on the edge segment, discontinuity across $`z<0`$, exact factorisation | Written proof for the iterated integral in a fixed order; independently checked |
| Full integrand: support in a null slab and exact split into two edge pieces | Written proof; independently checked |
| Leading term at both ends of an edge piece: one unit of $`M[z^p]`$ each | Closed form; independently checked |
| Each edge piece equals its two leading terms up to a single pole | Written proof for an explicit cube representation, uniform in $`\eta`$; independently checked |
| The single pole of each edge piece and of the regulated integral | Written proof. An edge piece is $`\kappa_\eta(2/\eta^2)\mathcal L_\eta[F]+O(1)`$ with the regulated circle functional $`\mathcal L_\eta`$: it has no single pole of its own, for $`z^p`$ at every square and either sign of $`\varrho`$, and for the weights of section 12 with spacelike diagonals (corollary to the one-dimensional form, CUSP_LOCAL_MODEL section 11.5). $`\epsilon^2st\,I_\eta[F]`$ (units $`\vert t\vert=1`$) is $`4M[F]+2\eta[(\log(s/t)+2\gamma_E)M[F]+M_{\log}[F]]+O(\eta^2)`$, with $`\log(s/t)=\log\vert s/t\vert+i\pi`$ in both timelike regions (GATE_6_BOUNDS Corollary M′, from the Mellin–Barnes form). The two derivations agree, the coefficient is confirmed to $`10^{-11}`$ at three points, and the single poles that pySecDec found for the box are those of the closed form to $`10^{-10}`$ with spacelike diagonals and within pySecDec's error, $`2\times10^{-9}`$, with a timelike one. Independently checked, with corrections |
| Double pole of the full integral from the Lorentzian domain, weight $`z^p`$, spacelike diagonals | Written proof; independently checked. Iterated integral in a fixed order, $`-i0`$ removed first |
| The same for the three benchmark weights: double pole $`4M[F]`$, spacelike diagonals | Written proof; independently checked. Same iterated integral; no contour, certificate or Mellin–Barnes |
| The same with the $`-i0`$ removed last: the limit of the absolutely convergent real integral | Written proof; independently checked (one range corrected on review) |
| The Feynman integral equals the integral over the global contour | Written proof, resting on the certificate (verified for every square) and on the properties of the contour in $`D`$ dimensions, which are now proved in full (GATE_6_CONTOUR Appendix A, GATE_6_PHASE section 9.8); independently checked |
| The edge jump equals the residue of the collinear pole | Written proof; independently checked; numerically exact |
| The two edge pieces add up to the box function; meromorphy in $`\eta`$ for $`z^p`$ | Follows from the contour link; independently checked; identity confirmed numerically to 12 digits |
| Meromorphy in $`\eta`$ near 0 for the three benchmark weights, all regions: a pole of order at most two | Written proof (Theorem M of GATE_6_BOUNDS), same conditions as the contour result; the continuation formula is confirmed numerically to $`10^{-21}`$ |
| The double pole is uniform in the square: $`\vert\epsilon^2st\,I_\eta[F]-4M[F]\vert\le C_F\,\eta\,(1+\vert\log\vert s/t\vert\vert)`$ at every light-like square, all regions | Written proof (Theorem U of GATE_6_BOUNDS), from the Mellin–Barnes form and its reflection $`s\leftrightarrow t`$; independently checked, confirmed numerically for $`\vert s/t\vert`$ from $`10^{-12}`$ to $`10^{12}`$. The logarithm is the known $`\log(st)/\epsilon`$ of the box |
| Geometric and Lorentzian cycles give the same functional on holomorphic weights after push-forward to $`\log z`$ | Theorem G of GATE_6_GLOBAL: at every light-like square, with a rate; this is Theorem U restated with two elementary lemmas; independently checked. No chain-level comparison of the two cycles: GATE_6_PROOF section 6 remains open, and an earlier claim that this document settles it was withdrawn on review |
| The Lorentzian chain attached to the geometric cycle near the cusps, as chains (cusp-local model) | GATE_6_GLOBAL section 7. In the cusp-local model: an explicit polynomial map resolves the cusp, and the Lorentzian chain on a slab through the cusp is homologous to a regularised chain whose leading part is a compact chain around the two exceptional divisors, with coefficient $`(e^{2\pi i\eta}-1)^{-2}`$ (Theorems T and A; A for weights growing more slowly than $`\vert z\vert^\eta`$). For the full integrand, with the transverse angle integrated: in tubes around the edge and around the next edge the keyhole chain of an edge piece is homologous to three regularised local chains at the corners, with weights $`1,\tfrac12,\tfrac12`$, plus chains with one circle or none (Proposition A″, two uses of Cauchy's theorem, confirmed to $`10^{-14}`$); the compact chain at the near end is a tube over the geometric cycle; and the edge piece minus the three corner terms has a single pole only (confirmed numerically against the cube integral). Independently checked, with corrections. Outside the tubes the chain is treated one divisor at a time (Proposition R for $`p<0`$; Proposition R′, with the circle of the keyhole kept, for $`-1<\operatorname{Re}p<1-\eta`$ and for weights holomorphic on $`\vert\operatorname{Im}L\vert<\pi+\delta_1`$; parts 2 and 3, near the cusp $`x_3`$ and the rest, written out in three charts with a lemma for moving boundaries and reviewed with corrections; the last two steps, at the tube around the edge (3,4) and a dominating function for the rest, written out afterwards and reviewed with two corrections): the faces, with coefficients $`1,1,1,\tfrac12`$, reproduce the exact single pole of the edge piece (the divisor over $`x_3`$ exactly, the rest to $`10^{-6}`$). With spacelike diagonals and $`0<\eta<\tfrac12`$ the contour of GATE_6_CONTOUR and the keyhole chain are homologous in the sense of Proposition H: a homology at fixed $`\varepsilon`$ relative to the edges and the null lines through the cusps along $`p_1`$, then $`\varepsilon\to0`$ on the integrals (shrink, straight homotopy to a null field along $`p_1`$ that vanishes at the cusps, closing in $`\alpha`$). Lemmas H1–H4 are proved and reviewed, with corrections (the last, Lemma H4, the integrability of the end chain at $`\varepsilon=0`$, region by region with explicit bounds at the cusps); the step from $`\Sigma`$ to the end chain is also written at $`\varepsilon=0`$ directly, with tubes around the edges and lines whose face integrals tend to zero along sequences of radii (Lemma H5 reviewed internally twice and Lemma H5′ once, corrections applied; the cusp-cap estimate is a scaling argument). The slice homologies to $`K`$ assemble into one chain for iterated integrals (Lemma S: the form vanishes on the vertical faces; the arc bound corrected after an internal review); absolute integrability of $`K`$ as a chain is not proved. One global resolved space now exists: the blow-up of $`G(2,4)`$ along the strata of the octahedral configuration (the four cusps and the two complex points null-separated from all four, the twelve null lines joining them, the eight planes), smooth with normal crossings for all six Plücker divisors, invariant under $`S_4`$ and the real structure, with no chart choices (reviewed internally; a first attempt failed its criterion and is recorded). The chains are not yet lifted into it. Each compact torus covers the tube over the geometric cycle once, with the same sign of period at all four cusps; in the fourth homology of the complement of the four cones ($`\cong\mathbb Z`$), at $`\eta=0`$ for single-valued weights, the near-end compact chain is $`+1`$ times example 36's oriented tube (reviewed internally, with a second independent route; for weights with branches only the periods are compared). An amendment adopted before the outcome lets the gate close through condition 2 alone, by a chain meeting condition 1's analytic standards; the gate is still open. Still open for condition 2: the lifts of the chains into the global space, integrability of the keyhole chain as a chain, the cusp caps, the twisted local system on the divisors, and the homotopy from the tori to the tubes (GATE_6_PROOF, ledger). Not done: with a timelike diagonal, the piece in which $`x_{01}^2`$ changes sign on the cut (a candidate chain over a rotated transverse base resolves the pinch; with the McShane envelope of the slice conditions as null field the four-dimensional homotopy from the contour has no wrong-sign zero on 11 149 probes, and it reduces to three pointwise conditions that hold on the sampled points; an internal review found the envelope discontinuous and unbounded next to the null hyperplane through $`x_3`$, where they fail, so a continuous end field, those conditions with constants, the Stokes step and integrability are not proved; with a uniform mass and a rotation proportional to it the special base points disappear from the slice construction, uniformly as the mass goes to zero, but that limit as chains is not done) (the other timelike piece satisfies the tube identity, with its second far corner on the prolongation of the next edge). Two constraints are explicit: the attachment is necessarily local (the far propagator vanishes on the global product chain), and the rotated ray of the model is not a chain for the full integrand |
| A numerical integral over the contour itself, with no Feynman parameters and no Mellin–Barnes form, spacelike diagonals | Computed: agrees with the proved value to about $`10^{-3}`$, within its statistical error, in five runs: the weight $`1`$ at two squares, and $`z^{0.2}`$, $`z^{0.1+0.4i}`$ and $`\log^2z+\pi^2`$ at the first (GATE_6_CONTOUR section 12 D); independently checked. A paired comparison on the same lines resolves the displacement: the contour integral equals the residue sum to $`4\times10^{-6}`$, and leaving out the Jacobian is detected at five standard errors. Not done with a timelike diagonal |
| The regulated box by sector decomposition, with an outside code (pySecDec) | Double pole, single pole and finite part agree with the proved expansion to $`10^{-10}`$ with spacelike diagonals and to $`10^{-8}`$ in both timelike regions; it confirms the phase for $`t>0`$ that a review had corrected (GATE_6_BOUNDS section 5) |
| The Mellin–Barnes values used as references | Enclosed rigorously with Arb ball arithmetic, radius below $`10^{-24}`$; the quadrature values lie inside |
| Three-loop weight from the literature: circle mean against the known four-loop coefficient, planar and non-planar | Agrees to $`10^{-13}`$ and $`10^{-10}`$. A check on a known value, not a prediction. The hypotheses of the theorem are proved for this weight: holomorphy at $`z=-1`$ is an exact identity in $`\mathbb Q[i\pi,\zeta_3,\zeta_5]`$, computed in rational arithmetic (`geocusp.hpl_exact`), and the growth bound follows |
| A timelike diagonal in position space | Exact slab and keyhole structure; each edge piece is a one-dimensional integral whose continuation converges absolutely with a proved $`O(1/\eta)`$ remainder, and the two add up to the continued box to $`10^{-16}`$. Derived in timelike kinematics, with no global contour in $`x_0`$ and no Mellin–Barnes: for $`z^p`$, $`|\operatorname{Re}p|<1-\eta`$, both signs, in both timelike regions, the integral with the displacement removed last (taken as an iterated integral at positive displacement, where every step converges absolutely) is the sum of the two continued pieces. The iterated integral with the displacement removed first exists only for one sign of $`\operatorname{Re}p`$ in each region (two opposite light cones meet) and equals the same sum there. By superposition the double pole is $`4M[F]`$ for the three benchmark weights, without the contour. Four independent reviews, no error found in the final form. The iterated integral is the unordered integral over $`\mathbb R^D`$ wherever that converges absolutely, which is proved for $`-(1-2\eta)<\operatorname{Re}p<\tfrac12-\eta`$ in the region $`s<0<t`$ and the mirror interval in the other (CUSP_LOCAL_MODEL Lemma 13.1, a complete estimate that replaces the earlier power counting). A direct computation organised differently reproduces the total to $`10^{-6}`$–$`10^{-8}`$ at eight points |
| Phase of the cross-ratio on the contour, timelike diagonal | Proved: $`\vert\arg z\vert\le2\pi+0.1908`$ for every square, with a suitable contour at each square, and exactly $`2\pi`$ outside the ball of radius $`2R`$, under explicit conditions on the constants checked in interval arithmetic (GATE_6_PHASE); also for the contour in $`D`$ dimensions. Seven rounds of automated review. The exact value $`2\pi`$ inside that ball is false in general: a review found admissible constants with an excess of order $`10^{-7}`$ |
| The box from Feynman parameters, from the Mellin–Barnes form and continued through $`\eta=0`$ | Agree to $`10^{-9}`$ or better for $`\eta`$ from 0.99 down to $`10^{-10}`$, spacelike and timelike, and for $`p`$ up to the ends of its range. The parameter quadratures were wrong below $`\eta\approx0.01`$ until every long range was done in closed form; an independent review then found further failures at the ends of the range of $`p`$, repaired the same way |
| Absolute convergence over $`\mathbb R^D`$ at positive displacement | Proved, with the exact range of powers: a criterion for arbitrary exponents that is necessary and sufficient (CUSP_LOCAL_MODEL Lemmas 13.1′, 13.1″) |
| Each edge piece as a single integral of a $`{}_2F_1`$ | Exact: agrees with the cube integral and the box to $`10^{-15}`$ |
| Review by a specialist | **Not done** |

![A numerical integral over the contour itself against the proved values](docs/figures/direct_integral.png)

![The phase of the cross-ratio on the contour reaches plus and minus two pi](docs/figures/phase_map.png)

The first figure compares a numerical integral over the contour itself
with the proved value, in five runs. The second shows the
phase of $`z`$ on a slice through the square. Four more figures are in
GATE_6_CONTOUR, GATE_6_BOUNDS and GATE_6_GLOBAL; `scripts/make_gate6_figures.py`
draws all of them.

The contour argument was written and machine-checked in one working
session. An internal review found one substantial gap and several smaller
ones, which are repaired in the documents. A second internal review of the
repairs found them correct in substance and added qualifications, which are
stated. Since then separate automated reviews, each with its own
high-precision implementation of the contour, have gone through the
contour document part by part: the properties of the contour, in four
dimensions and written out in full for $`D`$ dimensions; the chain from
the contour integral to the Mellin–Barnes form; and the phase bound. They
found the argument correct in substance and a number of defects, all
repaired: one certificate condition coded with a factor missing
(harmless numerically; every cover was rerun), one bound in a limit
lemma that did not hold where it was used, statements that were not
precise, conditions used but not listed, a sign in a normalisation, and a
claim about integer extra dimensions that is false (the argument uses
$`4<D<5`$). The list is in
[GATE_6_CONTOUR](docs/GATE_6_CONTOUR.md) section 13. Two checks that do
not go through the argument have been added: a numerical integral over
the contour itself, and an evaluation of the regulated box by an outside
code. Both agree with the proved values. It has not been read
by a specialist. Treat it as a proposed proof.

## Quick start

Python 3.10 or later.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[test]'

make test        # 656 tests, about half an hour; six are skipped (three need the files of arXiv:1911.10174, three need JAX or python-flint)
make examples    # 63 example groups, about three minutes
```

Individual pieces:

```bash
PYTHONPATH=src python -m geocusp.solver                       # desktop window
PYTHONPATH=src python -m geocusp.solver functional            # the four functionals on a weight
PYTHONPATH=src python -m geocusp.solver edge --position 0.4   # Lorentzian edge chain
PYTHONPATH=src python -m geocusp.solver two-loop              # three-loop coefficient
PYTHONPATH=src python -m geocusp.solver contour --region=+-   # survey of the contour, with the range of arg z
PYTHONPATH=src python -m geocusp.solver certificate           # the inequalities the contour proof needs
PYTHONPATH=src python -m geocusp.solver threshold --sigma 0.3 # convergence of |z^p|: needs |Re p| < eta
PYTHONPATH=src python -m geocusp.solver cusp                  # the regulated cusp term of a weight, two ways
PYTHONPATH=src python -m geocusp.solver edge-piece --exponent 0.3 --ratio 2.5   # an edge piece against the box
PYTHONPATH=src python -m geocusp.solver slab --region=-+      # support and keyholes along a null direction
PYTHONPATH=src python -m geocusp.solver interval --low 1.0 --high 1.2            # certificate in interval arithmetic
PYTHONPATH=src python -m geocusp.solver phase --region=+-     # proved bound on |arg z|, timelike diagonal
PYTHONPATH=src python -m geocusp.solver phase --region=-+ --low 2.2 --high 2.21  # the same in interval arithmetic
PYTHONPATH=src python -m geocusp.solver box --eta 1e-4        # the box three ways, valid for small eta
PYTHONPATH=src python -m geocusp.solver uniform --region=-+ --eta 1e-3   # the double pole from |s/t| = 1e-12 to 1e12
PYTHONPATH=src python -m geocusp.solver direct --lines 256 --processes 4  # a numerical integral over the contour itself
PYTHONPATH=src python -m geocusp.solver equivalence --ratio 0.376          # both cycles on the line of log z
PYTHONPATH=src python -m geocusp.solver twisted --etas 0.3 0.1 0.01       # the cusp-local chain as a twisted cycle
PYTHONPATH=src python -m geocusp.solver attachment                        # the three corners of an edge piece, full integrand
PYTHONPATH=src python -m geocusp.solver singlepole                        # the single pole of an edge piece and of the box
PYTHONPATH=src python -m geocusp.solver converge --powers 1.3 0.7 1.3 0.7 --eta 0.1   # convergence over R^D
PYTHONPATH=src python -m geocusp.solver holomorphy            # exact expansion of the weights at z = -1
PYTHONPATH=src python -m examples.lorentzian_all_cusps        # one example group
```

## What is computed

### One-loop geometry

In the momentum-twistor chart

```math
AB=\begin{pmatrix}1&x&0&-y\\0&z_0&1&w\end{pmatrix},\qquad x,y,z_0,w>0,
```

the canonical form is

```math
\Omega_4^{(1)}=\frac{dx}{x}\wedge\frac{dy}{y}\wedge\frac{dz_0}{z_0}\wedge\frac{dw}{w},
```

and the four-point cross-ratio is

```math
z=\frac{\langle AB12\rangle\langle AB34\rangle}{\langle AB23\rangle\langle AB14\rangle}=\frac{y\,z_0}{w\,x}.
```

- Blowing up the adjacent-propagator intersection $`y=w=0`$ with
  $`y=\rho\eta`$, $`w=\rho`$ gives a simple radial pole with residue
  $`1/(x\,\eta\,z_0)`$.
- The ordinary blow-up of the strict collinear line has zero radial residue.
  The weighted blow-up with weights (1, 1, 2) has residue $`-1/(a\,z\,D)`$
  and a variable cross-ratio.

### Two-loop logarithm integrand

```math
I_4^{(2)}=-\frac{n_{12}}{D_1D_2\,X_{12}},\qquad
n_{12}=w_1x_1+w_2x_2+y_1z_1+y_2z_2,\qquad D_i=w_ix_iy_iz_i .
```

- This integrand is derived here from the inequalities of the region
  $`\langle AB_1AB_2\rangle<0`$, by cutting it into five generalised
  simplices and adding their forms
  ([FROM_GEOMETRY](docs/FROM_GEOMETRY.md)).
- Under the collective scaling $`y_i,w_i\sim\rho`$ the integrand scales as
  $`\rho^{-4}`$, so the form has a logarithmic radial pole.
- The 24 orders of iterated residues give four distinct values. Independent
  one-loop residues do not factorise at two loops.

### Cusp anomalous dimension

With the finite weights $`\bar F^{(L-1)}(z)`$ and the unit-circle mean

```math
M[F]=\frac{1}{2\pi}\int_{-\pi}^{\pi}F(e^{i\phi})\,d\phi,\qquad
\Gamma^{(L)}_{\rm cusp}=-\frac{4}{L}\,M\big[\bar F^{(L-1)}\big],
```

the code returns

| Loop order | Weight | Mean | Coefficient |
| --- | --- | --- | --- |
| 1 | $`-1`$ | $`-1`$ | $`4`$ |
| 2 | $`\log^2z+\pi^2`$ | $`2\pi^2/3`$ | $`-4\pi^2/3`$ |
| 3 | published two-loop weight | $`-11\pi^4/15`$ | $`44\pi^4/45`$ |

The overall constant of the rule is fixed at one loop. Orders two and three
check the published rule and the transcribed weights against known values. The weights themselves are taken from the
literature; the one-loop-lower weight is also recomputed here from its
parameter integral.

## The contour result

Take the frozen-loop integral over the insertion point $`x_0`$, with every
invariant carrying the Feynman $`-i0`$. Near the light-like edge through
$`x_j`$ and $`x_{j+1}`$, the integral over the directions transverse to the
edge produces a collinear singularity whose coefficient is

```math
\frac{d\beta}{\beta(1-\beta)}\times
\begin{cases}-2\pi i\,M[F], & 0<\beta<1 \quad\text{(on the edge)}\\[2pt] 0, & \text{elsewhere on the null line.}\end{cases}
```

The factor $`M[F]`$ arises because the image of the real integration region
in the $`\log z`$ plane is a path from one lip of $`z=-1`$ to the other,
which can be deformed to the unit circle. The path
leaves the principal sheet, with $`|\arg z|\le2\pi`$, and the weighted
blow-up above is exactly the collinear scaling of the edge.

What supports it:

- exact identities for all four invariants in global coordinates;
- the statement computed at all four cusps, on both edges of each, in all
  three real kinematic regions;
- the two-loop weight continued onto its second sheet, giving
  $`-11\pi^4/15`$;
- an explicit, continuously differentiable integration contour whose
  properties reduce to inequalities evaluated by a certificate, in
  interval arithmetic for every light-like square in the three regions;
- written proofs of absolute convergence (for polynomially bounded weights,
  and for $`z^p`$ with $`|\operatorname{Re}p|`$ below the regulator) and of
  the equality with the Mellin–Barnes form of the regulated integral.

What it does not do:

- The edge statement is four-dimensional and unregulated: it gives the
  coefficient of a collinear singularity, not the double pole of the
  regulated integral. The double pole is derived separately, by two
  routes. From the parametric integral, each cusp contributes one unit of
  $`M[z^p]`$ and the two poles belong to the two edges at the cusp, in all
  three regions. In position space, the same contour closing splits the
  regulated integral exactly into two edge pieces, each equal to its two
  end terms up to a single pole, and the edge jump is the residue of the
  collinear pole of that derivation; see
  [The four-cusp decomposition](#the-four-cusp-decomposition) and
  [CUSP_LOCAL_MODEL](docs/CUSP_LOCAL_MODEL.md). What the position-space
  route does not treat is the integral at zero displacement in orders
  other than the one used (the null coordinate first).
- The three-loop value from the edge chain equals the circle mean by
  Cauchy's theorem, so it is not an independent check.
- With a timelike diagonal, the bound $`|\arg z|\le2\pi`$ on the
  contour holds on the contours surveyed but is not a property of the
  construction: a review found admissible constants for which the phase
  exceeds $`2\pi`$ by about $`10^{-7}`$ inside the ball of radius $`2R`$.
  What is proved is the bound the argument needs, below $`3\pi`$, and a
  much closer one ([GATE_6_PHASE](docs/GATE_6_PHASE.md)): at most
  $`2\pi+0.1908`$ for every square, in interval arithmetic, and exactly $`2\pi`$ outside that ball.

Earlier statements found to be wrong and corrected in the documents: the
exchange of integrals was claimed on lines where the integral does not
converge absolutely; a hard cutoff on the collinear invariants does
not reproduce the double pole for weights that grow at $`z\to0,\infty`$, and
dimensional regularisation cannot be treated as a real shift on a
four-dimensional contour.

## The four-cusp decomposition

Freeze the far propagator at a cusp. What is left is a triangle with two
light-like sides. In light-cone coordinates
$`x_0=x_2+\alpha p_1+\beta p_2+y_\perp`$ all three invariants are linear in
$`\alpha`$, and closing the $`\alpha`$ contour gives, exactly:

- the integral vanishes unless $`0<\beta<1`$: it is supported on the edge
  segment;
- on the segment it is a discontinuity across the negative $`z`$ axis: the
  two sides of the edge are the two lips;
- the rest factorises into three independent integrals,

```math
i\int_0^1d\beta\,\beta^{\eta-1}(1-\beta)^\eta\int_0^\infty\frac{dy\,y^{\eta-1}}{1+y}
\int_{-\pi}^{\pi}d\phi\,(1+e^{-i\phi})^\eta\,F\big(e^{i\phi}/((1-\beta)(1+y))\big),
```

  over the position along the edge, the collinear scale and the path
  between the lips.

Each of the first two gives a pole $`1/\eta`$, and the third gives
$`2\pi M[F]`$. Because the measure is a product, the region where both
collinear scales vanish needs no separate estimate. For $`F=z^p`$,
$`\eta-1<\operatorname{Re}p<1+\eta`$, the result is

```math
2\pi i\,\Gamma(1+\eta)\,\frac{\Gamma(\eta)^2\,\Gamma(1+p-\eta)}{\Gamma(1+p)^2\,\Gamma(1-p+2\eta)}\;\approx\;\frac{2\pi i}{\eta^2}\,\frac{\sin\pi p}{\pi p},
```

and the four cusps add to the known coefficient. The derivation is for the
iterated integral in a fixed order (the light-cone coordinate $`\alpha`$
first); the integral is not absolutely convergent, and other orders are
not treated.

For the full integrand, with the far propagator, the same contour closing
is still exact. All four invariants are linear in $`\alpha`$, and the
integral along that null direction is supported in the slab between the
null hyperplanes through $`x_4`$ and $`x_3`$. Inside the slab it is a
discontinuity across the light cone of $`x_3`$ on one side of the edge
$`(1,2)`$ and across that of $`x_4`$ on the other: one piece for the edge
$`(2,3)`$ and one for the edge $`(4,1)`$.

That the full integral equals the sum of the four cusp terms up to a single
pole is proved for the Feynman-parameter form, by elementary estimates on
the simplex, in all three regions. In position space the leading term at each
end of each edge piece is computed, and each gives one unit: at the near
end one pole from the endpoint and one from a collinear limit, at the far
end half a pole from the endpoint and two collinear limits. The estimate
that the rest is a single pole is proved, in variables in which each edge
piece is a positive integral over a cube. This gives the double pole of
the full integral from the Lorentzian domain for the weight $`z^p`$ and
spacelike diagonals, as an iterated integral in a fixed order with the
$`-i0`$ removed first, and by superposition for the three benchmark
weights: the double pole is $`4M[F]`$. This route uses no global contour,
no certificate and no Mellin–Barnes. With a timelike diagonal each edge
piece continues to an explicit convergent integral carrying two units,
and in those kinematics the integral is proved to be their sum, by an
explicit change of variables, with a direct numerical computation as a
check. See
[CUSP_LOCAL_MODEL](docs/CUSP_LOCAL_MODEL.md).

## Solver

`geocusp.solver` evaluates four functionals of a weight
$`F=\sum_kc_k\log^kz+Az^p`$: the circle mean, the period over the capped
cycle on the weighted divisor, the Mellin–Barnes double pole, and the
Lorentzian edge chain. It also handles the two-loop weight, surveys the
integration contour in any of the three kinematic regions, evaluates the
certificate of its conditions, and shows the convergence threshold for
powers. For the position-space derivation it evaluates the regulated cusp
term of a weight, an edge piece with its two end terms and the remainder,
the integral along a null direction with its keyholes in any kinematic
region, and the certificate in interval arithmetic over a range of
squares. It runs locally, with no server and no network access.
The desktop window needs Tk; every function is also available from the
command line as shown in [Quick start](#quick-start).

## Documentation

| Document | Contents |
| --- | --- |
| [GATE_6_CLOSURE](docs/GATE_6_CLOSURE.md) | The edge statement and the comparison of the two integration chains |
| [GATE_6_BOUNDS](docs/GATE_6_BOUNDS.md) | All cusps and regions, error bounds, the regulator, the expansion through first order in $`\eta`$, and a status table |
| [GATE_6_CONTOUR](docs/GATE_6_CONTOUR.md) | The explicit contour, its certificate, convergence, and the regulated integral; in an appendix, its properties in $`D`$ dimensions written out; section 13 lists the reviews and what remains |
| [CUSP_LOCAL_MODEL](docs/CUSP_LOCAL_MODEL.md) | The cusp-local triangle, and the double pole as a sum over cusps without Mellin–Barnes; the edge pieces and their single pole |
| [GATE_6_FUNCTIONAL](docs/GATE_6_FUNCTIONAL.md) | The functionals on the Mellin family, and the solver |
| [FROM_GEOMETRY](docs/FROM_GEOMETRY.md) | The two-loop form from its inequalities; the membership test for the sampler |
| [GATE_6_PHASE](docs/GATE_6_PHASE.md) | The phase of the cross-ratio on the contour with a timelike diagonal: a bound close to $`2\pi`$, with its conditions |
| [THREE_LOOP_WEIGHT](docs/THREE_LOOP_WEIGHT.md) | The published three-loop function: its circle mean against the four-loop coefficient, and whether the theorem applies to it |
| [GATE_6_GLOBAL](docs/GATE_6_GLOBAL.md) | The two cycles: the same functional on the line of $`\log z`$; as chains, a comparison in the cusp-local model, in tubes around the edges and one divisor at a time outside them, with what is still open (a global homology); and the relation to gluon amplitudes, polygons and spin chains |
| [GATE_6_PROOF](docs/GATE_6_PROOF.md) | The earlier regulated-cap approach and its obstruction |
| [MATHEMATICAL_MODEL](docs/MATHEMATICAL_MODEL.md) | Charts, forms and integrands used by the code |
| [BENCHMARK_VALIDATION](docs/BENCHMARK_VALIDATION.md) | How to reproduce the suite, and what each check establishes |
| [Example guide](examples/README.md) | The 63 example groups with their derivations |
| [References](docs/references.md) | Papers and software |

Start with GATE_6_CLOSURE, then section 7 of GATE_6_BOUNDS for the status of
every statement.

## Repository layout

```text
src/geocusp/      implementation
  residue.py, negative_geometry.py      one- and two-loop algebra
  benchmark.py, contours.py             weights and the contour rule
  lorentzian_cusp.py, lorentzian_edges.py   the edge chain, all cusps and regions
  feynman_contour.py, schwinger.py      the contour, its certificate, the regulated integral
  certificate_iv.py                     the certificate in interval arithmetic
  phase_bound.py, phase_bound_iv.py     the phase of the cross-ratio on the contour, timelike diagonal
  scaled_limit.py                       both certificates up to the degenerate squares, in scaled variables
  contour_mp.py                         the contour in arbitrary precision, for the regions where float64 fails
  contour_integral.py                   a numerical integral over the contour itself
  rigorous.py                           Arb enclosures of the Mellin–Barnes values (optional python-flint)
  twisted_cycle.py                      the Lorentzian chain as a regularised twisted cycle: the model, the corners and tubes of an edge piece, the faces of its chain
  contour_homology.py                   from the contour to the keyhole chain: the null field, the margin, the zero without the cusp cutoff (80 digits)
  cusp_local.py                         position space: edge pieces, keyholes, timelike kinematics, the single pole of an edge piece
  coulomb.py                            a uniform (Coulomb-branch) mass as the regulator: the massive box against the Mellin-Barnes expansion
  pinch_regions.py                      the collinear pinch in the twistor chart, the weights of its blow-up, and the global octahedral resolution (exact)
  hpl.py, hpl_exact.py                  harmonic polylogarithms; exact expansion at z = -1
  solver.py, solver_gui.py              command line and desktop window
examples/         63 worked example groups (python -m examples.run_suite)
tests/            656 tests
docs/             derivations and status; docs/figures and docs/data hold the figures and the runs behind them
scripts/          runners for the wider campaign; make_gate6_figures.py draws the figures
external/         pysecdec, arb and sage: working checks with outside packages; the rest are untested templates
```

## Scope and limits

- **The top weight is an input.** $`\bar F^{(2)}`$ comes from the
  literature. At one order lower the chain is computed here: the two-loop
  form from its inequalities, then $`\bar F^{(1)}`$ by quadrature. The same
  has not been done at three loops.
- **The contour is selected by physics, not positivity.** It follows from
  the Lorentzian real structure and the Feynman prescription. It is not
  derived from positivity of the amplituhedron.
- **The circle is already in the literature.** arXiv:2112.06956 eq. (2.19)
  writes the functional as a contour between the two lips of $`z=-1`$. What
  is added here is its Lorentzian origin at a light-like edge, an explicit
  contour, and hypotheses with a proof for a class of weights. See
  [GATE_6_CLOSURE](docs/GATE_6_CLOSURE.md) section 9.
- **Reproduction is not derivation.** The three cusp coefficients test the
  rule and the transcribed weights against known values.
- **The relation $`dz/z=d\eta/\eta`$ is immediate** from $`z=\eta z_0/x`$ and
  is not evidence for any identification.
- **The earlier regulated-cap programme** of GATE_6_PROOF is bypassed, not
  resolved.
- **The two cycles are not shown to be homologous globally.** They give
  the same functional (GATE_6_GLOBAL, Theorem G), and as chains they are
  compared in the cusp-local model, in tubes around the edges, and one
  divisor at a time outside them. With spacelike diagonals the contour
  and the keyhole chain are homologous in the sense of Proposition H (at
  fixed $`\varepsilon`$, then $`\varepsilon\to0`$ on the integrals),
  with all its lemmas proved and reviewed, with corrections. With a timelike
  diagonal one of the
  two edge pieces is not treated as a chain: in it two propagators pinch
  the real line from opposite sides on a surface away from the edges,
  so its chain must leave the real transverse domain.
- **No specialist review.**

## Other components

The repository began as a wider programme linking a matrix model, emergent
geometry, the amplituhedron and an entropy source. Only the amplituhedron and
contour parts are developed. The rest are separate sandboxes with no derived
link between them:

- `matrix_model.py`: Langevin simulation of a small bosonic Yang–Mills matrix
  integral. It has no fermions and is not the IKKT model.
- `continuum.py`: a one-dimensional diffusion equation with a source inserted
  by hand.
- `amplituhedron.py`: samples the positive Grassmannian and pushes forward.
  The samples are now tested by the sign-flip characterisation, which does
  not use the construction. The `canonical_proxy` weight is a visual aid,
  not the canonical form.
- `physics_maps.py`: declared ansätze, not results.
- `external/`: two of the adapters are now used for the cusp calculation.
  `external/pysecdec` evaluates the regulated box by sector decomposition
  and compares it with the proved expansion; it is run by hand and its
  results are recorded there. `external/arb` prints rigorous enclosures of
  the Mellin–Barnes values, and the code behind it is tested when
  python-flint is installed. `external/sage/twisted_cohomology.py`
  computes the twisted cohomology of the resolved cusp-local model with
  Sage (run by hand; output recorded in the file). The others (FEniCSx, Firedrake, deal.II, Meep,
  QuTiP, OpenFOAM and so on) are short templates for partial differential
  equations, electromagnetism and quantum dynamics. They have no bearing on
  this integral and none is exercised by the tests.

`make full` runs that wider campaign.

## Citation and licence

Released under the [MIT licence](LICENSE). Citation metadata is in
[CITATION.cff](CITATION.cff); GitHub's "Cite this repository" button uses it.

The physics this builds on is in the papers listed in
[docs/references.md](docs/references.md), in particular Arkani-Hamed, Henn
and Trnka, *Nonperturbative Negative Geometries* (arXiv:2112.06956), and
Dixon et al., *Multi-Loop Negative Geometries* (arXiv:2605.28926).
