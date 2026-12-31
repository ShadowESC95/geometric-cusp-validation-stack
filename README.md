# Geometric Cusp Validation Stack

A symbolic and numerical study of the four-point light-like Wilson loop with
a Lagrangian insertion in planar N=4 super Yang–Mills. The cusp anomalous
dimension is a unit-circle average of the insertion function,
$`\Gamma^{(L)}=-\tfrac4L\,M[\bar F^{(L-1)}]`$ with
$`M[F]=\tfrac1{2\pi}\oint F`$. This repository asks where that circle comes
from in the Lorentzian position-space integral over the insertion point, and
how far the answer goes as a statement about integration cycles rather than
numbers. It also covers the geometry behind it: blow-ups and residues of the
canonical form, the two-loop logarithm integrand, the resolution of the
polar divisor.

**Main results.**

- **The edge statement.** At a light-like edge the real integration region,
  with the Feynman $`-i0`$, maps to a path between the two lips of
  $`z=-1`$; the unit circle is one representative. The collinear
  singularity has jump $`-2\pi i\,M[F]`$ on the edge segment and none off it.
- **The four-cusp decomposition.** The double pole of the regulated integral
  is $`4M[F]`$, a sum of four cusp terms, each a triangle with two
  light-like sides. It is derived from the real Lorentzian domain, for the
  three benchmark weights and $`z^p`$, uniformly over the light-like square.
- **Which weights the rule needs.** Poles in two quarter strips of
  $`|\operatorname{Im}\log z|<\pi`$ add or subtract their residue; other
  sheets do not enter. So the rule needs holomorphy on the principal strip.
- **The geometry.** The weights $`(1,1,2)`$ of the blow-up that carries the
  unit-circle functional are picked by the tie plane and the Lorentzian
  real structure. One global resolved space exists: the blow-up of $`G(2,4)`$
  along the strata of an octahedral configuration, smooth with normal
  crossings, with no chart choices.
- **The cycles.** The Lorentzian chain is compared with four copies of the
  geometric cycle step by step. The near-end compact chain is $`+1`$ times
  the geometric cycle as a homology class, for every weight holomorphic near
  the unit circle. The full chain-level identity is **not** proved; the
  open steps are listed in the [status table](#status-at-a-glance).

At a glance:

- **845 tests** (842 pass; 3 need data files that are not distributed here and are skipped) and **63 worked example groups**, all passing
- Python 3.10 or later; core dependencies NumPy, SciPy, SymPy, mpmath, Matplotlib, pandas; optional JAX, python-flint, pySecDec, VTK, Pillow, Plotly, and the programs Singular and Sage for the algebraic checks
- A desktop window, **Cusp Studio**: solver pages, a 1D-to-nD explorer, and renders through matplotlib, VTK, ParaView, Blender, SALOME and FreeCAD, and interactive Plotly pages ([docs/STUDIO.md](docs/STUDIO.md))
- MIT licensed. No review by a specialist yet: "reviewed" in this repository means internal reviews

## Contents

- [Status at a glance](#status-at-a-glance)
- [Quick start](#quick-start)
- [Cusp Studio, the solver and the figures](#cusp-studio-the-solver-and-the-figures)
- [What is computed](#what-is-computed)
- [The contour result](#the-contour-result)
- [The four-cusp decomposition](#the-four-cusp-decomposition)
- [Documentation](#documentation)
- [Repository layout](#repository-layout)
- [Scope and limits](#scope-and-limits)
- [Other components](#other-components)
- [Citation and licence](#citation-and-licence)

## Status at a glance

"Reviewed" and "independently checked" mean internal reviews; no specialist
has reviewed this work (last row). Checks marked as set before the run had
their pass criteria written down before the computation; failures are kept
in the documents.

**Geometry and the contour rule.**

| Result | Status |
| --- | --- |
| One-loop chart, brackets and canonical form | Exact (computer algebra) |
| Blow-up residues at the cusp, ordinary and weighted | Exact |
| Where the weights $`(1,1,2)`$ come from: the divisors with a log pole and $`z`$ as a coordinate are those of the tie plane $`w_d=w_b+w_c`$, and the real structure selects $`(1,1,2)`$ among them | Exact (computer algebra) at a generic point of an edge and at the cusp corner. The cusp fan (20 charts) depended on the chart; it is replaced by the global space below |
| One global resolved space: the blow-up of $`G(2,4)`$ along the strata of the octahedral configuration (the four cusps and the two complex points null-separated from all four, the twelve null lines joining them, a $`(1,1,2)`$ step on every line, the eight planes) | Exact at the six fixed points (28 cones, smooth after every step, normal crossings for all six Plücker divisors, invariant under $`S_4`$ and the real structure); the six charts cover $`G(2,4)`$. Reviewed internally, with an independent check in all 28 charts. A first attempt failed its pre-set criterion and is recorded |
| Two-loop integrand: scaling and order dependence of residues | Exact |
| Two-loop integrand derived from the inequalities of its region | Exact (re-derivation of a published form) |
| Residue recursion for that form: coordinates to zero or infinity in every order, and the quadric, to every depth | Exact: 10 080 and 29 920 residues compared with the forms of the faces from their inequalities, no mismatch |
| The two-loop region as a positive geometry in the strict sense | Falsified: one chain of residues gives 2, not $`\pm1`$. The form is a signed sum over pieces, as expected for the logarithm of the amplitude |
| Sampler tested by the sign-flip characterisation, $`k=1,2`$ | Passes; agrees with linear programming at $`k=1`$ |
| Cusp coefficients $`\Gamma^{(1)}, \Gamma^{(2)}, \Gamma^{(3)}`$ from the contour rule | Reproduced from published weights |
| Lorentzian edge chain equals the unit-circle mean | Computed to $`10^{-8}`$ in every case tested |
| Two-loop weight is regular at $`z=-1`$ | Proved |
| Which weights the unit-circle rule needs: poles in two quarter strips of $`\vert\operatorname{Im}\log z\vert<\pi`$ add or subtract their residue, other sheets do not enter | Pre-set negative control on the collinear coefficient, 21 cases; the full double pole for such weights not computed |
| Three-loop weight from the literature: circle mean against the known four-loop coefficient, planar and non-planar | Agrees to $`10^{-13}`$ and $`10^{-10}`$. A check on a known value, not a prediction. The hypotheses of the theorem are proved for this weight: holomorphy at $`z=-1`$ is an exact identity in $`\mathbb Q[i\pi,\zeta_3,\zeta_5]`$, computed in rational arithmetic (`geocusp.hpl_exact`), and the growth bound follows |

**The double pole.**

| Result | Status |
| --- | --- |
| Explicit integration contour, all kinematic regions | Constructed; conditions verified in interval arithmetic for every light-like square; every box rechecked with a second interval engine (Arb), with the same decisions (run 42) |
| Regulated integral of $`z^p`$ equals the Mellin–Barnes form | Written proof, for $`\vert\operatorname{Re}p\vert`$ below the regulator |
| Double pole equals $`4M[F]`$ for the weights $`\bar F^{(0)},\bar F^{(1)},\bar F^{(2)}`$ | Written proof, at every square where the certificate passes; the certificate is verified in interval arithmetic for every light-like square, with constants scaled with the square near the degenerate ones |
| Cusp-local model: a light-like triangle, double pole $`\sin\pi p/(\pi p)`$ | Exact closed form |
| Double pole is the sum of the four cusp-local models, without Mellin–Barnes | Written proof (parametric integral). All three regions; independently checked |
| Exact formula for the cusp-local model of a general weight: $`F`$ on the path between the lips of $`z=-1`$, smeared over width $`\eta`$ | Written proof for the model defined through its parametric form; independently checked |
| Cusp-local model derived from the Lorentzian domain: support on the edge segment, discontinuity across $`z<0`$, exact factorisation | Written proof for the iterated integral in a fixed order; independently checked |
| Full integrand: support in a null slab and exact split into two edge pieces | Written proof; independently checked |
| Leading term at both ends of an edge piece: one unit of $`M[z^p]`$ each | Closed form; independently checked |
| Each edge piece equals its two leading terms up to a single pole | Written proof for an explicit cube representation, uniform in $`\eta`$; independently checked |
| Each edge piece as a single integral of a $`{}_2F_1`$ | Exact: agrees with the cube integral and the box to $`10^{-15}`$ |
| The single pole of each edge piece and of the regulated integral | Written proof. An edge piece is $`\kappa_\eta(2/\eta^2)\mathcal L_\eta[F]+O(1)`$ with the regulated circle functional $`\mathcal L_\eta`$: it has no single pole of its own, for $`z^p`$ at every square and either sign of $`\varrho`$, and for the weights of section 12 with spacelike diagonals (CUSP_LOCAL_MODEL section 11.5). $`\epsilon^2st\,I_\eta[F]`$ (units $`\vert t\vert=1`$) is $`4M[F]+2\eta[(\log(s/t)+2\gamma_E)M[F]+M_{\log}[F]]+O(\eta^2)`$, with $`\log(s/t)=\log\vert s/t\vert+i\pi`$ in both timelike regions (GATE_6_BOUNDS Corollary M′). The two derivations agree to $`10^{-11}`$ at three points; pySecDec's single poles for the box agree to $`10^{-10}`$ (spacelike) and within its error, $`2\times10^{-9}`$ (timelike). Independently checked, with corrections |
| Double pole of the full integral from the Lorentzian domain, weight $`z^p`$, spacelike diagonals | Written proof; independently checked. Iterated integral in a fixed order, $`-i0`$ removed first |
| The same for the three benchmark weights: double pole $`4M[F]`$, spacelike diagonals | Written proof; independently checked. Same iterated integral; no contour, certificate or Mellin–Barnes |
| The same with the $`-i0`$ removed last: the limit of the absolutely convergent real integral | Written proof; independently checked (one range corrected on review) |
| Absolute convergence over $`\mathbb R^D`$ at positive displacement | Proved, with the exact range of powers: a criterion for arbitrary exponents that is necessary and sufficient (CUSP_LOCAL_MODEL Lemmas 13.1′, 13.1″) |
| The Feynman integral equals the integral over the global contour | Written proof, resting on the certificate (verified for every square) and on the properties of the contour in $`D`$ dimensions, proved in full (GATE_6_CONTOUR Appendix A, GATE_6_PHASE section 9.8); independently checked |
| The edge jump equals the residue of the collinear pole | Written proof; independently checked; numerically exact |
| The two edge pieces add up to the box function; meromorphy in $`\eta`$ for $`z^p`$ | Follows from the contour link; independently checked; identity confirmed numerically to 12 digits |
| Meromorphy in $`\eta`$ near 0 for the three benchmark weights, all regions: a pole of order at most two | Written proof (Theorem M of GATE_6_BOUNDS), same conditions as the contour result; the continuation formula is confirmed numerically to $`10^{-21}`$ |
| The double pole is uniform in the square: $`\vert\epsilon^2st\,I_\eta[F]-4M[F]\vert\le C_F\,\eta\,(1+\vert\log\vert s/t\vert\vert)`$ at every light-like square, all regions | Written proof (Theorem U of GATE_6_BOUNDS), from the Mellin–Barnes form and its reflection $`s\leftrightarrow t`$; independently checked, confirmed numerically for $`\vert s/t\vert`$ from $`10^{-12}`$ to $`10^{12}`$. The logarithm is the known $`\log(st)/\epsilon`$ of the box |
| A uniform (Coulomb-branch) mass gives the same leading coefficient, half the double pole, for $`z^p`$ | Mellin–Barnes lemma; direct quadrature within the pre-set bound in 16 cases; known in substance (Alday–Henn–Plefka–Schuster); one loop only |
| A timelike diagonal in position space | Exact slab and keyhole structure; each edge piece is a one-dimensional integral whose continuation converges absolutely with a proved $`O(1/\eta)`$ remainder, and the two add up to the continued box to $`10^{-16}`$. For $`z^p`$, $`\vert\operatorname{Re}p\vert<1-\eta`$, both signs, in both timelike regions, the integral with the displacement removed last (an iterated integral at positive displacement, where every step converges absolutely) is the sum of the two continued pieces, with no global contour and no Mellin–Barnes. The iterated integral with the displacement removed first exists only for one sign of $`\operatorname{Re}p`$ in each region (two opposite light cones meet) and equals the same sum there. By superposition the double pole is $`4M[F]`$ for the three benchmark weights. Four independent reviews, no error found in the final form. The iterated integral is the unordered integral over $`\mathbb R^D`$ wherever that converges absolutely, proved for $`-(1-2\eta)<\operatorname{Re}p<\tfrac12-\eta`$ in the region $`s<0<t`$ and the mirror interval in the other (CUSP_LOCAL_MODEL Lemma 13.1). A direct computation organised differently reproduces the total to $`10^{-6}`$–$`10^{-8}`$ at eight points |
| Phase of the cross-ratio on the contour, timelike diagonal | Proved: $`\vert\arg z\vert\le2\pi+0.1908`$ for every square, with a suitable contour at each square, and exactly $`2\pi`$ outside the ball of radius $`2R`$, under explicit conditions on the constants checked in interval arithmetic (GATE_6_PHASE); also for the contour in $`D`$ dimensions. Seven rounds of automated review. The exact value $`2\pi`$ inside that ball is false in general: a review found admissible constants with an excess of order $`10^{-7}`$ |
| The box from Feynman parameters, from the Mellin–Barnes form and continued through $`\eta=0`$ | Agree to $`10^{-9}`$ or better for $`\eta`$ from 0.99 down to $`10^{-10}`$, spacelike and timelike, and for $`p`$ up to the ends of its range. The parameter quadratures were wrong below $`\eta\approx0.01`$ until every long range was done in closed form; an independent review then found further failures at the ends of the range of $`p`$, repaired the same way |
| A numerical integral over the contour itself, with no Feynman parameters and no Mellin–Barnes form, spacelike diagonals | Agrees with the proved value to about $`10^{-3}`$, within its statistical error, in five runs: the weight $`1`$ at two squares, and $`z^{0.2}`$, $`z^{0.1+0.4i}`$ and $`\log^2z+\pi^2`$ at the first (GATE_6_CONTOUR section 12 D); independently checked. A paired comparison on the same lines resolves the displacement: the contour integral equals the residue sum to $`4\times10^{-6}`$, and leaving out the Jacobian is detected at five standard errors. Not done with a timelike diagonal |
| The regulated box by sector decomposition, with an outside code (pySecDec) | Double pole, single pole and finite part agree with the proved expansion to $`10^{-10}`$ with spacelike diagonals and to $`10^{-8}`$ in both timelike regions; it confirms the phase for $`t>0`$ that a review had corrected (GATE_6_BOUNDS section 5) |
| The Mellin–Barnes values used as references | Enclosed rigorously with Arb ball arithmetic, radius below $`10^{-24}`$; the quadrature values lie inside |

**The two cycles (Gate 6).** The aim is an identity between the Lorentzian
integration cycle and four copies of the geometric cycle on the weighted
divisor (example 36), as chains. The steps, in order:

| Step | Status |
| --- | --- |
| The same functional on holomorphic weights, after push-forward to $`\log z`$ | Theorem G of GATE_6_GLOBAL, at every light-like square, with a rate (Theorem U restated with two elementary lemmas); independently checked. Not a statement about chains; an earlier claim that it settles the question was withdrawn on review |
| Cusp-local model, as chains | An explicit polynomial map resolves the cusp; the Lorentzian chain on a slab through the cusp is homologous to a regularised chain whose leading part is a compact chain around the two exceptional divisors, with coefficient $`(e^{2\pi i\eta}-1)^{-2}`$ (Theorems T and A; A for weights growing more slowly than $`\vert z\vert^\eta`$). Written proof; independently checked (GATE_6_GLOBAL section 7) |
| Full integrand, in tubes around the edges | The keyhole chain of an edge piece is homologous to three regularised corner chains, with weights $`1,\tfrac12,\tfrac12`$, plus chains with one circle or none (Proposition A″, confirmed to $`10^{-14}`$). The compact chains are tubes over the geometric cycle: at the near end exactly (Proposition T‴), at the far end to leading order (Proposition T⁗). The edge piece minus the three corner terms has a single pole only. Independently checked, with corrections |
| Full integrand, outside the tubes | One divisor at a time (Proposition R for $`p<0`$; Proposition R′, with the keyhole's circle kept, for $`-1<\operatorname{Re}p<1-\eta`$ and for weights holomorphic on $`\vert\operatorname{Im}L\vert<\pi+\delta_1`$): the faces, with coefficients $`1,1,1,\tfrac12`$, reproduce the exact single pole of the edge piece. Written out in three charts; reviewed, with corrections |
| From the contour to the keyhole chain (spacelike diagonals, $`0<\eta<\tfrac12`$) | A homology in the sense of Proposition H: shrink, straight homotopy to a null field along $`p_1`$ that vanishes at the cusps, closing in $`\alpha`$; Lemmas H1–H4 proved and reviewed, with corrections. Also written at zero Feynman regulator (Lemmas H5, H5′, Proposition H at $`\varepsilon=0`$), with tubes whose face integrals tend to zero; reviewed internally twice, corrections applied. The faces next to the cusps are written out (Lemmas H5″, H7: a time-dependent margin and a pairing of the derivatives of the null field; reviewed internally twice); the side of the line tube next to a cusp is checked numerically |
| The slice homologies as one chain (Lemma S) | The form vanishes identically on the vertical faces; the arcs are controlled after an exhaustion in $`\vert\alpha\vert`$. An identity of iterated integrals over one chain. The keyhole chain is absolutely integrable as a chain (Lemma S′: slice by slice its integral is bounded by that of the end chain's majorant), for keyholes comparable to the distance to the nearest zero; the passage to the keyholes of the later propositions is still a family of slice homologies. Reviewed internally, with corrections |
| Orientation and sign against the geometric cycle | Each compact torus covers the tube once, with the same sign of period at all four cusps. In the fourth homology of the complement of the four cones ($`\cong\mathbb Z`$), at $`\eta=0`$, the near-end compact chain is $`+1`$ times example 36's oriented tube (period $`+(2\pi i)^4`$ to $`10^{-10}`$). Reviewed internally, with a second route and direct checks at the other cusps |
| Weights with branches | At $`\eta=0`$: on the cover where $`\log z`$ is single-valued, $`H_4\cong\mathbb Z`$ is generated by the lifted capped tube. The near-end chain and the two far-end corner tori lift to closed chains in that class, at all four cusps (both diagonals spacelike). This holds for every weight holomorphic near the unit circle: $`z^p`$ for every complex $`p`$, polynomials in $`\log z`$, the benchmark weights. Periods agree to $`1.4\times10^{-12}`$ at the near end and $`3\times10^{-8}`$ at the far end ($`10^{-12}`$ in an independent check). Two failed far-end runs are recorded. Reviewed internally. At $`\eta\ne0`$ (Lemma T4): on the closed bidisc $`L`$ stays within an explicit $`O(\sqrt{R_Y})`$ of the segment, so for weights holomorphic only near it each corner's compact identity holds (rectangle $`=c_c\times`$ torus, to $`2\times10^{-15}`$ for five weights holomorphic on no strip); the closed corner chain, whose tails leave the segment, is not covered. One pre-set criterion failed (a coarse loop quadrature, traced), and two corner controls were inconclusive. Reviewed internally, with corrections. Globally (Proposition F): for weights holomorphic on a strip wider than $`2\pi+4e`$ plus Proposition H's margin, with polynomial growth, which include the benchmark weights and the three-loop weight, the decomposition of the keyhole chain holds as an identity of periods over the same chains, superposed from the identities for $`z^p`$ over two lines; it is not a class identity for those weights. Reviewed internally, with corrections |
| Twisted cohomology in Baikov variables | Dimension 3: proved for every $`\eta\notin\mathbb Z`$ when $`p\notin\mathbb Z`$ (reviewed internally), with the cohomology concentrated in degree 4: for $`2\eta\notin\mathbb Z`$ and every $`p`$ (Proposition K: the local system is acyclic near the hyperplane at infinity, whose monodromy is $`e^{-4\pi i\eta}`$, by exact data at the vertex of the cone at infinity and at the four edge points; $`\chi=3`$ by inclusion–exclusion, in agreement with the critical points of the master function), and for $`\eta\in\tfrac12+\mathbb Z`$ and $`p\notin\mathbb Z`$ (Proposition K′, part 14: the twist of $`G`$ is trivial there, so a Gysin sequence moves the question to $`G=0`$; the quadric minus the four coordinate planes is acyclic, through a $`-1`$ from the tangencies at the four corners, and the three classes are residues at infinity; exact data, and a registered finite-field test passed: the character sums over that quadric vanish in all 162 cases, and the reciprocal $`L`$-function of the cone at infinity is a cubic of weight 2 at all seven points). The double pole of the period of $`z^q`$ is $`4M[z^q]`$ for every $`q`$, from the one pinch of its Mellin–Barnes form ($`q=p-2,\dots,p+2`$ agree to $`10^{-11}`$); $`z^{p-1},z^p,z^{p+1}`$ are independent for $`\eta\ne0`$ (one failed criterion recorded). The Baikov frame: Lemma P's reduced space is the Baikov space ($`G=-\tfrac14T(T+1)\sigma`$), so the reduced chains are Baikov twisted chains; $`(e^{2\pi i\eta}-1)^2`$ times the regularised corner chain is, for the model integrand, a twisted cycle equal to the torus at $`\eta=0`$ (for the full integrand the tails of the near-end chain meet the far propagator's divisor, a registered check that failed, run 37). At $`\eta=0`$ the three power forms span one class: integration by parts over two finite fields gives $`z^qw=(M[z^q]/M[z^{p+1}])\,z^{p+1}w`$, at three $`(p,t)`$, with a rank drop of 2 that needs all four edges and infinity resonant together. Proposition S proves this for all $`q\in p+\mathbb Z`$: the stabiliser of the null square in the conformal group makes $`F(z)\,w=d(P^{-1}\mathcal F(z)\,\eta_H)`$ off $`z=-1`$ (the light cones of the two quadruple-cut points), with $`\mathcal F'=F/z`$, so a compact cycle on which $`\mathcal F`$ is single-valued sees $`F`$ only through $`\mathcal F`$ over $`z=-1`$, and $`M[F]`$ is the difference of its two principal values. Proposition S′: $`u_q/\eta`$ is the explicit form $`K\varphi_q w`$, and the first-order relation found by the review reduces to the exactness of one form at $`\eta=0`$, certified by integration by parts and explained by cycles: the corner tori annihilate it one by one through the residue mechanism, and the hard-region cycle of part 13 fixes the last coordinate (part 12; registered searches for a primitive in the stabiliser frame failed; the frame degenerates on $`z=-1`$, which the searches suggest, but do not prove, is the obstruction; two registered parity predictions failed). Proposition J: the window's two torsion directions at $`\eta=0`$ are $`\sigma_az^{p+1}w`$, with $`\sigma_a`$ the conformal factors of the stabiliser's two scaling generators; they come from two classes of $`H^3`$ that exist at $`\eta=0`$ (explicit 3-cycles $`S^2\times S^1`$ with nonzero periods), so $`H^3`$ jumps, since it vanishes for $`\eta\notin\mathbb Z`$ (Propositions K and K′). The corner tori are compact cycles at $`\eta=0`$ on which $`\tau_a`$ has period $`\sigma_a`$(corner) times that of $`z^{p+1}w`$ (to $`10^{-11}`$, a registered prediction; an earlier prediction that these vanish failed and is recorded), so the torsion is genuine; with Proposition K, $`H^4`$ and $`H^3`$ jump at $`\eta=0`$ (the cohomology depends only on $`\eta`$ mod 1). Part 13: the holomorphic families of compact cycles form a free lattice of rank 3 whose reduction lies in the kernel of the torsion, so $`\dim H^4(0)\ge5`$ (Lemma L); part 15 bounds it by 20, with $`H^1=0`$ and $`\dim H^2\le1`$ (Proposition M: the double cover $`w^2=16G`$ removes the twist of $`G`$, and the boundary of the quadric that compactifies it fails to have normal crossings only at the edges, the corners and the vertex at infinity; its Euler characteristics are checked by two independent computations at four points and follow for all $`s,t`$ from the type of $`G`$ on each coordinate subspace, run 35, where a registered rule failed: the first, probabilistic, run over $`\mathbb Q`$ was not reproducible; at two points a $`D`$-module computation like part 16's, on the complement in $`\mathbb P^3`$ of the coordinate planes and a quadric cone, gives $`h^3_c(X_H)=4`$, $`h^4_c(X_H)=1`$ and so the bound $`h^3\le14`$ there, run 36, reviewed internally, review 27), and a registered finite-field test at eight points (and six more in the internal review) fits the reciprocal $`L`$-function $`(1-\zeta\ell^3T)(1-\ell T)(1-\zeta\ell T)^4/(1-\zeta\ell^2T)^3`$; part 17 proves good reduction at the integers for every odd $`\ell\nmid st(s+t)`$ (Proposition GR: the boundary of the quadric resolved to normal crossings over $`\mathbb Z_{(\ell)}`$, checked by exact unit conditions and Singular's standard bases over $`\mathbb Z`$, then Illusie's and Deligne's specialisation theorems), and one sum at each point exceeds the bound that $`h^2=0`$ would impose (Lemma E), so $`h^2=1`$ and $`h^4=h^3+2`$ there (an earlier reading of $`h^3\ge3`$ off the fit did not follow, and is corrected); $`(h^2,h^3,h^4)=(1,3,5)`$ is conjectured; part 16 computes $`\dim H^4(0)=5`$ exactly at $`(s,t,p)=(-1,-3,\tfrac14)`$ (Proposition N: Singular's localisation, Gröbner basis and $`b`$-function, then the last step of the Oaku–Takayama integration as linear algebra, 421 353 relations in 2 380 unknowns, of rank 2 375 at three primes, with the kernel lifted to $`\mathbb Q`$ and checked exactly; four controls of dimension 3 passed; the module `geocusp.dmodule_integration` reproduces it from the shipped ideal; the same computation gives 5 at $`(-1,-3,\tfrac13)`$ and $`(-1,-2,\tfrac13)`$, so also at $`t/s=2`$ for all but finitely many $`p`$ modulo 1, and by part 18 at every $`t/s`$ (Proposition LT: the dimensions at the integers do not depend on $`t/s`$; reviewed internally, with corrections) (step 5, with the same pipeline, after the reviews below); Singular's, Risa/Asir's and Macaulay2's own integrations, registered as cross-checks, were ended unfinished by the system's out-of-memory daemon; three were relaunched unchanged, did not finish, and are not running (30 December 2026), so the value 5 at $`\eta=0`$ rests on this one pipeline; reviewed internally twice, reviews 23 and 24), and part 17 then gives $`(h^2,h^3,h^4)=(1,3,5)`$ there (Theorem P: Proposition N with one finite-field sum at $`\ell=13`$, and independently at $`\ell=5`$; reviewed internally, review 25), and so, at $`t/s=3`$, for all but finitely many $`p`$ modulo 1 (semicontinuity in the monodromy, with Lemma L); the part of each period analytic at $`t=0`$ is the period of one such family, with at most a simple pole on every form, and its residue sees only $`z_1z_2\,z^pw`$ among the window's classes, so that form is not exact at $`\eta=0`$ and the five window classes are independent (Lemma A, Proposition Φ; a registered exact test on 91 forms at three points and two primes passed); and the class identity of condition 2 for $`z^p`$ follows from one hypothesis on the tube families (Theorem C; the hypothesis is open, and as stated it is not well posed at the near ends, by the failed check above); without it, the leading coefficient of the class follows wherever $`\dim H^4(0)=5`$, so at the points of part 16 (Proposition T\*: there the families of compact cycles reduce at $`\eta=0`$ to exactly the common kernel of the two torsion forms, by a dimension count, and the torus sums lie in it, because the symmetry of the square reverses the torsion; reviewed internally, with corrections, review 30; the non-resonance that the regularisation assumes holds on a log resolution, review 29). In the saturated frame (the forms $`v_{p-1},v_p`$ and a third divided by $`\eta`$; the first two stay independent in the full cohomology at $`\eta=0`$, the third has an explicit representative only from the window's certificate), the necessary condition that the class identity of condition 2 imposes at the double pole, in one direction the power forms cannot see, is satisfied: the subleading Mellin–Barnes coefficients equal the corner tori's periods of $`v_q`$, near end plus half the far tori, to a few $`10^{-9}`$ at two points and in closed form (a registered prediction; it re-expresses the two end terms of CUSP_LOCAL_MODEL section 11 at the level of classes); the other hidden direction adds no condition at the double pole: with the torsion, $`z^{p+1}w`$, $`v_p`$ and $`z_1z_2\,z^pw`$ span the window's classes at $`\eta=0`$, and both sides vanish on the last (the pole bound; the corner values), so the double poles are consistent with the class identity in every direction the window sees (a registered selection rule for a third form with a double pole failed and is recorded). So no frame of cycles stays a basis against the three power forms (an internal review found that even their saturation has index $`\eta^3`$), and at the double pole their three identities are one: every window form has at most a double pole, by a pinch count of its Mellin–Barnes form, transported by the box identity of CUSP_LOCAL_MODEL section 13 (checked numerically on six forms; reviewed internally). Fifteen failed predictions (one exploratory) and seven failed checks recorded; an unfinished review found a missing sign $`(-1)^{\lvert n\rvert}`$ between window forms and Euclidean boxes, confirmed by a registered prediction (it changes no earlier value). Reviewed internally thirteen times (reviews 9 to 21), with corrections |
| **The chain-level identity (condition 2)** | **Open.** New: in locally finite twisted homology of the complement, the contour, the end chain and the keyhole chain (plus a vertical face on which the form vanishes) are one class (Theorem L, reviewed internally twice; the $`D`$-dimensional form of Proposition H (a) it uses is now written out and reviewed internally); a fuller assembly failed internal review and is recorded. A normal-crossings compactification of the complement is constructed (Lemma C, with Singular), so the class has a unique regularisation for non-integer $`p`$. The reduced-space chains lift to the complement: the transverse fibre is a segment, and the reduced forms are its push-forwards in every frame (Lemma P, reviewed internally, with corrections). The decomposition into corner chains follows from it under two stated hypotheses. Those hypotheses are reduced to one chain on the tube boundaries (Lemma J, Proposition P′, reviewed internally, with corrections; a first draft that claimed them in full was rejected and is recorded), and that chain is now written for the edge piece $`0<\beta<1`$: its joins are fixed in the fibre coordinates of the corner charts and are regularised with one circle at each corner (Lemma A‴, reviewed internally, with corrections). The quarter claim of Proposition R that it uses is proved at real base points (reviewed internally, with corrections; it needs $`R_y\ge R_xR_Y`$), and at complex ones under three added conditions on the radii (Lemma Q, reviewed internally, with corrections). The other edge piece is $`T^\eta`$ times the first piece of the relabelled square, with $`T'=1/T`$ (Lemma O). It is checked slice by slice and for the joins around $`(4,1)`$, with the rest inherited at $`T'`$; reviewed internally, with corrections. Each regularised corner chain is $`c_c`$ times a tube over the geometric cycle in the resolved coordinates (Lemma T3, reviewed internally, with corrections). That tube is joined to example 36's own at all three ends, the caps included, by a translation and a straight homotopy of degree 2 (reviewed internally, with corrections), which avoids the divisors for small $`R_r`$ (Lemma T3, part 6, reviewed internally, with corrections). The remainder's faces, the chain on the tube boundaries and the vertical face are given by Lemma V and Proposition W′, and its solid chains by Lemma W and Proposition W (each reviewed internally, with corrections; W′ also corrects W's action at $`Y`$). The tameness of the keyhole chain itself is now given without W′'s table (Corollary D: the exponents are deformed by a monomial in the four cones and the mass, on a compactification with the circle at infinity blown up, and continued back; normal crossings checked with Singular for every $`T>0`$, the deformation by an exact linear programme; reviewed internally, with corrections, and one registered test of the review failed its ratio rule and is kept). The regularising cycle it uses is now constructed in that relative form, through the real oriented blow-up and without Lemma W's circle actions (Propositions RB and D′; reviewed internally twice, with corrections; run 38's checks on two examples pass). So the six rows of W′ that are argued rather than checked, the J2 faces among them, are no longer needed for it. The vertical face's terms at $`I`$ are counted, and its corners with $`Y`$ near $`P_0`$ are added. No explicit radius is given for Lemma T3's homotopy, and the conclusion, a statement about classes, does not need one. An amendment, adopted before the outcome is known, lets condition 2 close the gate on its own, under condition 1's analytic standards (GATE_6_PROOF section 6). An internal review of the whole assembled argument for spacelike diagonals (run 41) finds it not closed. Three pieces are missing, none known to fail: the decomposition must use the tube-local corner chains, since at the near ends the chains with tails meet a cone; the target must be stated as an identity of chains, since the tori are not twisted cycles for $`\eta\ne0`$; and avoidance at complex base points in one chart needs explicit bounds. The periods do not need W′'s six argued rows |
| A timelike diagonal, as chains | Not done at zero displacement. In the piece where $`x_{01}^2`$ changes sign on the cut, two propagators pinch the real line from opposite sides, so the chain must leave the real transverse domain. A chain over a rotated transverse base resolves the pinch; its null field (the McShane envelope of the slice conditions) has no wrong-sign zero on 11 149 probes, but an internal review found it discontinuous next to the null hyperplane through $`x_3`$. A continuous end field replaces it (Lemma H6′, with Lemma C′; reviewed internally twice). With it Lemma H6's conditions hold next to the three hyperplanes, where the earlier field failed them. A second construction rotates the slice base by dilations about the three marked points of the pinch sphere: it separates the pinch, keeps the edges, needs only a bounded slope in $`\alpha`$, and leaves the weight-1 integral at positive displacement unchanged (Lemma TR; reviewed internally, with corrections). At positive displacement $`\varepsilon`$ it now gives a chain, homotopic to the real domain, for $`z^p`$ with $`\vert\operatorname{Re}p\vert<1-2\eta`$ (Proposition TR; reviewed internally, with corrections). The limit $`\varepsilon\to0`$ and the comparison with the geometric cycle are not done. The region $`s<0<t`$ is the relabelled $`s>0>t`$ (Lemma MP; reviewed internally twice). With a uniform mass and a rotation proportional to it the special base points disappear, uniformly as the mass goes to zero; that limit as chains is not done |
| Review by a specialist | **Not done** |

Two constraints are explicit: the attachment of the two chains is
necessarily local (the far propagator vanishes on the global product chain),
and the rotated ray of the cusp-local model is not a chain for the full
integrand.

![A numerical integral over the contour itself against the proved values](docs/figures/direct_integral.png)

![The phase of the cross-ratio on the contour reaches plus and minus two pi](docs/figures/phase_map.png)

The first figure compares a numerical integral over the contour itself with
the proved value, in five runs. The second shows the phase of $`z`$ on a
slice through the square. Four more figures are in GATE_6_CONTOUR,
GATE_6_BOUNDS and GATE_6_GLOBAL; `scripts/make_gate6_figures.py` draws all
six. Interactive versions of the six (zoom, values on hover) are in
`docs/figures/interactive`; open them in a browser after cloning (they load
plotly.js from its CDN). `--html` redraws them.

**How the contour argument was checked.** It was written and machine-checked
in one working session. An internal review found one substantial gap and
several smaller ones, which are repaired in the documents; a second internal
review found the repairs correct in substance and added qualifications. Since
then separate automated reviews, each with its own high-precision
implementation of the contour, have gone through the contour document part by
part: the properties of the contour, in four dimensions and in $`D`$
dimensions; the chain from the contour integral to the Mellin–Barnes form;
and the phase bound. They found the argument correct in substance and a
number of defects, all repaired: one certificate condition coded with a
factor missing (harmless numerically; every cover was rerun), one bound in a
limit lemma that did not hold where it was used, imprecise statements,
conditions used but not listed, a sign in a normalisation, and a false claim
about integer extra dimensions (the argument uses $`4<D<5`$). The list is in
[GATE_6_CONTOUR](docs/GATE_6_CONTOUR.md) section 13. Two checks that do not
go through the argument agree with the proved values: a numerical integral
over the contour itself, and the regulated box from an outside code. Treat
it as a proposed proof until a specialist has read it.

## Quick start

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[test]'          # add ,render for VTK, Pillow and Plotly; ,rigorous for python-flint

make test        # 845 tests, about an hour
make examples    # 63 example groups, about three minutes
make studio      # Cusp Studio, the desktop window
make figures     # the figures of the Gate 6 documents, and their interactive versions
make boundary    # the normal-crossings checks of Lemma C (needs Singular)
```

`make test` skips tests whose inputs are absent: three need the data files of
arXiv:1911.10174 (not distributed here), twenty-one need JAX or python-flint, one
needs an extended `long double`, the window test needs a display, one needs
Plotly, fourteen need Singular (on the `PATH` or in `GEOCUSP_SINGULAR`; see
[external/singular](external/singular/README.md)), one needs Macaulay2, and each external program
(ParaView, Blender, SALOME, FreeCAD) is tested only where it is installed.

From a terminal:

```bash
PYTHONPATH=src python -m geocusp.studio                        # Cusp Studio (geocusp-studio after pip install)
PYTHONPATH=src python -m geocusp.render list                   # the figures and the programs found here
PYTHONPATH=src python -m geocusp.render octahedron --backend blender
PYTHONPATH=src python -m geocusp.render all --backend plotly   # every scene as an interactive HTML page
PYTHONPATH=src python -m geocusp.solver functional             # the four functionals on a weight
PYTHONPATH=src python -m geocusp.solver edge --position 0.4    # Lorentzian edge chain
PYTHONPATH=src python -m geocusp.solver two-loop               # three-loop coefficient
PYTHONPATH=src python -m geocusp.solver contour --region=+-    # survey of the contour, with the range of arg z
PYTHONPATH=src python -m geocusp.solver certificate            # the inequalities the contour proof needs
PYTHONPATH=src python -m geocusp.solver threshold --sigma 0.3  # convergence of |z^p|: needs |Re p| < eta
PYTHONPATH=src python -m geocusp.solver cusp                   # the regulated cusp term of a weight, two ways
PYTHONPATH=src python -m geocusp.solver edge-piece --exponent 0.3 --ratio 2.5   # an edge piece against the box
PYTHONPATH=src python -m geocusp.solver slab --region=-+       # support and keyholes along a null direction
PYTHONPATH=src python -m geocusp.solver interval --low 1.0 --high 1.2            # certificate in interval arithmetic
PYTHONPATH=src python -m geocusp.solver phase --region=+-      # proved bound on |arg z|, timelike diagonal
PYTHONPATH=src python -m geocusp.solver phase --region=-+ --low 2.2 --high 2.21  # the same in interval arithmetic
PYTHONPATH=src python -m geocusp.solver box --eta 1e-4         # the box three ways, valid for small eta
PYTHONPATH=src python -m geocusp.solver uniform --region=-+ --eta 1e-3   # the double pole from |s/t| = 1e-12 to 1e12
PYTHONPATH=src python -m geocusp.solver direct --lines 256 --processes 4  # a numerical integral over the contour itself
PYTHONPATH=src python -m geocusp.solver equivalence --ratio 0.376          # both cycles on the line of log z
PYTHONPATH=src python -m geocusp.solver twisted --etas 0.3 0.1 0.01       # the cusp-local chain as a twisted cycle
PYTHONPATH=src python -m geocusp.solver attachment                        # the three corners of an edge piece
PYTHONPATH=src python -m geocusp.solver singlepole                        # the single pole of an edge piece and of the box
PYTHONPATH=src python -m geocusp.solver branches --end far --corner 2     # weights with branches: lifted chain against lifted tube
PYTHONPATH=src python -m geocusp.solver basis                             # twisted cohomology in Baikov variables: dimension 3
PYTHONPATH=src python -m geocusp.solver basis --fast --frame            # the Baikov frame: the map, the local frame, IBP at eta = 0
PYTHONPATH=src python -m geocusp.solver margins                           # the cusp-cap margin (H5'') and the keyhole slices (S')
PYTHONPATH=src python -m geocusp.solver lift                              # Lemma P: the transverse segment of the lift
PYTHONPATH=src python -m geocusp.solver boundary                          # Lemma C, with Singular
PYTHONPATH=src python -m geocusp.solver converge --powers 1.3 0.7 1.3 0.7 --eta 0.1   # convergence over R^D
PYTHONPATH=src python -m geocusp.solver holomorphy             # exact expansion of the weights at z = -1
PYTHONPATH=src python -m examples.lorentzian_all_cusps         # one example group
```

## Cusp Studio, the solver and the figures

**Cusp Studio** ([guide](docs/STUDIO.md)) is the desktop window. Every number
it shows is computed on your machine; there is no server and no network
access. Its pages:

- the original solver pages (the functionals of a weight, the Lorentzian edge
  chain, the contour, position space, the regulated-cap programme);
- pages for the newer results: the quarter-strip rule with poles you place,
  the double pole three ways with its uniformity and single pole, the
  Coulomb mass, the timelike construction with a mass, the fans and the
  global resolved space, the cycles (degrees, the sign against example 36,
  weights with branches), and the ledger of what is open;
- an **n-dimensional explorer** (1D to 8D): position space in coordinates
  adapted to the square, the cusp-local model, the real slice of the twistor
  chart, or a function you type, seen along a line, on a slice, on three
  planes, or as objects of $`\mathbb R^4`$ rotated in four dimensions; the
  light cones and the cap $`z=-1`$ drawn as zero sets; roots along a line and
  a Newton solver for chosen equations; export to VTK and contours in ParaView;
- a **render studio** and a page that lists the programs installed.

Long computations run in a separate process and can be cancelled; the
window stays responsive.

**The render command**, `geocusp-render`, draws the same scenes from a
terminal: the light-like square with its light cones, the octahedron of
strata, the fan at a cusp, the capped cycle and the quarter-strip figure.
It renders with matplotlib, VTK, ParaView (an image and a `.pvsm` state) or
Blender (Cycles, and a `.blend` file), writes interactive HTML pages with
Plotly, and exports exact solids through
SALOME or FreeCAD (STEP, BREP, STL and a document). Every program draws the
same scene, so the pictures mean the same thing. OpenFOAM, Elmer,
Code_Saturne and FDS are detected and listed but not used: these integrals
are not flow, structural or fire problems.

**`geocusp.solver`** evaluates four functionals of a weight
$`F=\sum_kc_k\log^kz+Az^p`$: the circle mean, the period over the capped
cycle on the weighted divisor, the Mellin–Barnes double pole, and the
Lorentzian edge chain. It also handles the two-loop weight, surveys the
integration contour in any of the three kinematic regions, evaluates the
certificate of its conditions and shows the convergence threshold for
powers. For the position-space derivation it evaluates the regulated cusp
term of a weight, an edge piece with its two end terms and the remainder,
the integral along a null direction with its keyholes, and the certificate
in interval arithmetic over a range of squares. For the chains it gives the
lifted periods of weights with branches, the twisted cohomology in Baikov
variables, the margins of the cusp caps and keyhole slices, the transverse
segment of Lemma P and the Singular checks of Lemma C. Every function is available
from the command line as shown in [Quick start](#quick-start);
`geocusp-solver gui` opens the original window and `geocusp-solver studio`
opens Cusp Studio.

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

The overall constant of the rule is derived from the definitions at one loop.
The factor $`1/L`$ from two loops on is not derived here: it is imported, as the
scaling $`\epsilon\to L\epsilon`$ of the exponentiated form. (What the double pole is once each edge's exponent is known is
Lemma E1 of the same page.) Given the one-loop
constant, that import is equivalent to the rule itself ([NORMALISATION](docs/NORMALISATION.md)). Orders two and three
check the published rule and the transcribed weights against known values.
The weights themselves are taken from the literature; the one-loop-lower
weight is also recomputed here from its parameter integral.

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
which can be deformed to the unit circle. The path leaves the principal
sheet, with $`|\arg z|\le2\pi`$, and the weighted blow-up above is exactly
the collinear scaling of the edge.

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
- With a timelike diagonal, the bound $`|\arg z|\le2\pi`$ on the contour
  holds on the contours surveyed but is not a property of the
  construction: a review found admissible constants for which the phase
  exceeds $`2\pi`$ by about $`10^{-7}`$ inside the ball of radius $`2R`$.
  What is proved is the bound the argument needs, below $`3\pi`$, and a
  much closer one ([GATE_6_PHASE](docs/GATE_6_PHASE.md)): at most
  $`2\pi+0.1908`$ for every square, in interval arithmetic, and exactly
  $`2\pi`$ outside that ball.

Earlier statements found to be wrong and corrected in the documents: the
exchange of integrals was claimed on lines where the integral does not
converge absolutely; a hard cutoff on the collinear invariants does not
reproduce the double pole for weights that grow at $`z\to0,\infty`$; and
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
first); the integral is not absolutely convergent, and other orders are not
treated.

For the full integrand, with the far propagator, the same contour closing
is still exact. All four invariants are linear in $`\alpha`$, and the
integral along that null direction is supported in the slab between the
null hyperplanes through $`x_4`$ and $`x_3`$. Inside the slab it is a
discontinuity across the light cone of $`x_3`$ on one side of the edge
$`(1,2)`$ and across that of $`x_4`$ on the other: one piece for the edge
$`(2,3)`$ and one for the edge $`(4,1)`$.

That the full integral equals the sum of the four cusp terms up to a single
pole is proved for the Feynman-parameter form, by elementary estimates on
the simplex, in all three regions. In position space the leading term at
each end of each edge piece is computed, and each gives one unit: at the
near end one pole from the endpoint and one from a collinear limit, at the
far end half a pole from the endpoint and two collinear limits. The
estimate that the rest is a single pole is proved, in variables in which
each edge piece is a positive integral over a cube. This gives the double
pole of the full integral from the Lorentzian domain for the weight $`z^p`$
and spacelike diagonals, as an iterated integral in a fixed order with the
$`-i0`$ removed first, and by superposition for the three benchmark weights:
the double pole is $`4M[F]`$. This route uses no global contour, no
certificate and no Mellin–Barnes. With a timelike diagonal each edge piece
continues to an explicit convergent integral carrying two units, and in
those kinematics the integral is proved to be their sum, by an explicit
change of variables, with a direct numerical computation as a check. See
[CUSP_LOCAL_MODEL](docs/CUSP_LOCAL_MODEL.md).

## Documentation

**Start here:** [GATE_6_CLOSURE](docs/GATE_6_CLOSURE.md) for the edge
statement, then section 7 of [GATE_6_BOUNDS](docs/GATE_6_BOUNDS.md) for the
status of every statement about the double pole, then section 6 of
[GATE_6_PROOF](docs/GATE_6_PROOF.md) for the ledger of the chain-level
identity.

| Document | Contents |
| --- | --- |
| [GATE_6_CLOSURE](docs/GATE_6_CLOSURE.md) | The edge statement; the comparison of the two integration chains at an edge; where the weights $`(1,1,2)`$ come from; the global resolved space |
| [GATE_6_BOUNDS](docs/GATE_6_BOUNDS.md) | All cusps and regions, error bounds, the regulator (including a uniform mass), the expansion through first order in $`\eta`$, and a status table |
| [GATE_6_CONTOUR](docs/GATE_6_CONTOUR.md) | The explicit contour, its certificate, convergence, and the regulated integral; its properties in $`D`$ dimensions (appendix); section 13 lists the reviews and what remains |
| [GATE_6_PHASE](docs/GATE_6_PHASE.md) | The phase of the cross-ratio on the contour with a timelike diagonal: a bound close to $`2\pi`$, with its conditions |
| [CUSP_LOCAL_MODEL](docs/CUSP_LOCAL_MODEL.md) | The cusp-local triangle; the double pole as a sum over cusps without Mellin–Barnes; the edge pieces and their single pole; the quarter-strip rule (section 12); timelike kinematics |
| [GATE_6_GLOBAL](docs/GATE_6_GLOBAL.md) | The two cycles: the same functional on the line of $`\log z`$ (Theorem G); as chains (section 7): the cusp-local model, tubes around the edges, one divisor at a time, Proposition H (with Lemmas H5″, H7 at the cusps), Lemmas S, S′ and N, the sign against example 36, weights with branches, Lemma T3 (the corner chains at $`\eta\ne0`$), Theorem L (one class) with Proposition H (a) in $`D`$ dimensions, Lemma C (a normal-crossings compactification), Lemma P (the lift of the reduced chains), Lemma J and Proposition P′ (its hypotheses, reduced to one chain), Lemma A‴ (that chain, on the tube boundaries); Lemma O (the other edge piece, by relabelling); Lemma Q (the quarter claim at complex base points); Lemmas Q′ and Q″ (explicit bounds at complex base points in Lemma M's chart, the $`\alpha`$-chart and part 1 of R and R′); Lemma W and Proposition W (tameness of the remainder's solid chains); Lemma B, Proposition D and Corollary D (the tameness of the keyhole chain, by deforming the exponents); the relation to gluon amplitudes, polygons and spin chains |
| [GATE_6_PROOF](docs/GATE_6_PROOF.md) | The gate's conditions, the adopted amendment, and the ledger of what is open for the chain-level identity (section 6); the earlier regulated-cap approach and its obstruction (sections 2 to 5) |
| [GATE_6_FUNCTIONAL](docs/GATE_6_FUNCTIONAL.md) | The functionals on the Mellin family, and the solver |
| [NORMALISATION](docs/NORMALISATION.md) | The conversion from the contour functional to $`\Gamma_{\rm cusp}`$: a table of conventions against the two source papers, the constant $`-8`$ derived from the definitions (complete at one loop), and the printed equations in each paper that disagree with its others |
| [THREE_LOOP_WEIGHT](docs/THREE_LOOP_WEIGHT.md) | The published three-loop function: its circle mean against the four-loop coefficient, and whether the theorem applies to it |
| [PHYSICAL_SCALE](docs/PHYSICAL_SCALE.md) | How the dimensionless results become physical: units, the coupling, the QCD cusp with its colour factors, an electroweak Sudakov example at TeV energies; entropy as an exploratory item outside Gate 6 |
| [FROM_GEOMETRY](docs/FROM_GEOMETRY.md) | The two-loop form from its inequalities; the membership test for the sampler |
| [MATHEMATICAL_MODEL](docs/MATHEMATICAL_MODEL.md) | Charts, forms and integrands used by the code |
| [REGULATOR_SPECTRUM](docs/REGULATOR_SPECTRUM.md) | A side note: the error of a finite Feynman $`i\varepsilon`$ at the cusp, as a positive spectrum with two-sided bounds |
| [STUDIO](docs/STUDIO.md) | Cusp Studio, the n-dimensional explorer and the render command |
| [BENCHMARK_VALIDATION](docs/BENCHMARK_VALIDATION.md) | How to reproduce the suite, and what each check establishes |
| [Example guide](examples/README.md) | The 63 example groups with their derivations |
| [References](docs/references.md) | Papers and software |

The other documents in `docs/` (ARCHITECTURE, RESEARCH_PLAN,
RESEARCH_PROTOCOL, RESULTS_AND_STATUS, SOFTWARE_MATRIX, OPTIONAL_INSTALL and
the run records) describe the code layout, the working method and the wider
campaign.

## Repository layout

```text
src/geocusp/                 implementation
  residue.py, negative_geometry.py          one- and two-loop algebra
  benchmark.py, contours.py                 the weights and the contour rule
  lorentzian_cusp.py, lorentzian_edges.py   the edge chain, all cusps and regions; the twistors of a real square
  feynman_contour.py, schwinger.py          the contour, its certificate, the regulated integral
  certificate_iv.py, scaled_limit.py        the certificate in interval arithmetic, up to the degenerate squares
  arb_interval.py                           a second interval engine (Arb), and the box-by-box recheck
  phase_bound.py, phase_bound_iv.py         the phase of the cross-ratio on the contour, timelike diagonal
  contour_mp.py, contour_integral.py        the contour in arbitrary precision; a numerical integral over it
  rigorous.py                               Arb enclosures of the Mellin–Barnes values (optional python-flint)
  cusp_local.py                             position space: edge pieces, keyholes, timelike kinematics, the quarter-strip rule
  contour_homology.py                       from the contour to the keyhole chain; the timelike construction
  twisted_cycle.py                          the chains as twisted cycles: the model, the corners and tubes, the sign, weights with branches
  twisted_basis.py                          the twisted cohomology in Baikov variables (dimension 3); the double pole on a basis; the Baikov frame; the Euler characteristics of the fibres of G
  singular_checks.py                        runs the Singular scripts of Lemma C
  dmodule_integration.py                    the dimension of H^4 at eta = 0 by D-module integration: Singular's steps, then exact linear algebra; the same for h^3_c(X_H) on the cone complement
  good_reduction.py                         good reduction at eta in Z: the unit conditions, the models over Z, the locus over F_l, Lemma E
  blowup_regularisation.py                  the regularising cycle through the real oriented blow-up (Proposition RB), on two examples
  timelike_end_field.py                     a continuous end field for a timelike diagonal (Lemmas H6′ and C′)
  timelike_base_field.py                    a rotation of the slice base that separates the timelike pinch, and the displacement over it (Lemma TR, Proposition TR)
  edge_exponents.py                         the double pole of the box when its four edges have different exponents (Lemma E1)
  chain_tameness.py                         the keyhole chain's tameness by deforming the exponents: the divisor rows, Lemma B, the normal crossings of beta = 0 (Singular)
  pinch_regions.py                          the collinear pinch, the weights of its blow-up, the global octahedral resolution (exact)
  coulomb.py                                a uniform (Coulomb-branch) mass as the regulator
  physical_scale.py                         the QCD cusp with colour factors; the Sudakov factor with a massive boson
  hpl.py, hpl_exact.py                      harmonic polylogarithms; exact expansion at z = -1
  solver.py, solver_gui.py                  command line and the original window
  render/                                   scenes and their backends: matplotlib, VTK, Plotly, ParaView, Blender, SALOME, FreeCAD
  studio/                                   Cusp Studio: pages, the n-dimensional explorer, the job runner and worker
  (others)                                  the wider campaign: matrix model, continuum, amplituhedron sampler, bridges
examples/                    63 worked example groups (python -m examples.run_suite)
tests/                       845 tests
docs/                        derivations and status; docs/figures and docs/data hold the figures and the runs behind them
scripts/                     runners for the wider campaign; make_gate6_figures.py; install_desktop_entry.py
external/                    pysecdec, arb, sage, singular and julia: working checks with outside packages; the rest are untested templates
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
- **The two cycles are not shown to be homologous as chains.** They give the
  same functional (Theorem G); the compact chains at both ends are the
  geometric cycle as a homology class at $`\eta=0`$, also for weights with
  branches; the steps from the contour to the compact chains are in place in
  the forms stated above, and the reduced chains lift to the complement
  (Lemma P). The chain on the tube boundaries that joins the later
  keyholes is written for both edge pieces (Lemma A‴, Lemma O). The
  keyhole chain is tame on Lemma S′'s range (Corollary D, with the
  regularising cycle of Proposition RB, GATE_6_GLOBAL section 7; reviewed
  internally, with corrections). It does not need the six rows of
  Proposition W′ that are argued rather than checked, the J2 faces among
  them (the earlier route through the remainder is Lemma W, Propositions W
  and W′, and Lemma V). An internal review of the whole assembled argument
  (run 41) finds three pieces missing: the decomposition with the tube-local
  corner chains, the target as an identity of chains, and complex base
  points in one chart. GATE_6_PROOF section 6 lists them. The third is now
  closed (Lemma Q′, run 43). A restatement of the first two was drafted. Its
  internal review found the proof not yet valid, with four errors to correct,
  and found two more charts that need explicit bounds (runs 43 and 44). Those
  bounds are now Lemma Q″ (run 45), and a test of the outer stage chart by
  chart passes (run 46). The restatement was rewritten with certified radius
  conditions (run 47). Its review found pieces still missing, now added; a
  second review (review 48) accepted it with changes and lists three blockers.
  The test at fixed $`\eta`$ with every row of the remainder computed
  separately passes at four cases, to $`2.2\times10^{-9}`$ relative, before the
  regulator limit (run 48b). A first run failed on the quadrature of one row
  and is kept (run 48). A third review (review 49) confirmed the pass and
  corrected the text drafted for the three blockers. A fourth (review 50)
  accepted the proof that the pieces fit together exactly once, with changes,
  and corrected a condition in Lemma M and a decay rate in Proposition R;
  neither changes a conclusion. A fifth (review 51) accepted the bounds of
  the rows, with changes, and found the radii certified for only one of the
  two edge pieces; they are now certified for both. The run is a numerical
  test, not a proof, and the restatement is not yet a proof.

  That the homotopy to example 36's own tube avoids the divisors is proved
  for small $`R_r`$, the caps included; no explicit radius is needed.
  Weights holomorphic only near the segment are covered as compact
  identities at each corner (Lemma T4).

  With a
  timelike diagonal one edge piece is not treated as a chain at all. Its end
  field is now continuous (Lemma H6′), and the region $`s<0<t`$ reduces to
  $`s>0>t`$ (Lemma MP).
- **The numbers are dimensionless.** They become physical through a coupling
  and an energy scale: N=4 super-Yang–Mills is not QCD, and the bridge is the
  part of highest transcendental weight and the colour factors. See
  [PHYSICAL_SCALE](docs/PHYSICAL_SCALE.md), which is not part of Gate 6.
- **No specialist review.**

## Other components

The repository began as a wider programme linking a matrix model, emergent
geometry, the amplituhedron and an entropy source. Only the amplituhedron
and contour parts are developed. The rest are separate sandboxes with no
derived link between them:

- `matrix_model.py`: Langevin simulation of a small bosonic Yang–Mills
  matrix integral. It has no fermions and is not the IKKT model.
- `continuum.py`: a one-dimensional diffusion equation with a source
  inserted by hand.
- `amplituhedron.py`: samples the positive Grassmannian and pushes forward.
  The samples are tested by the sign-flip characterisation, which does not
  use the construction. The `canonical_proxy` weight is a visual aid, not the
  canonical form.
- `physics_maps.py`: declared ansätze, not results.
- `external/`: these adapters are used for the cusp calculation.
  `external/pysecdec` evaluates the regulated box by sector decomposition and
  compares it with the proved expansion, and with Lemma E1 for unequal edge exponents (run by hand; results recorded
  there). `external/julia` counts critical points by homotopy continuation (run by hand). `external/arb` prints rigorous enclosures of the Mellin–Barnes
  values; the code behind it is tested when python-flint is installed.
  `external/sage/twisted_cohomology.py` computes the twisted cohomology of
  the resolved cusp-local model with Sage (run by hand; output recorded in
  the file). `external/singular` checks the normal-crossings resolution of
  the boundary of the complement (Lemma C) and counts the critical points
  of part 15's E6; it is tested where Singular is found.
  `external/macaulay2/euler_strata.m2` computes E6's Euler characteristics
  from CSM classes; it is tested where Macaulay2 is found. The others (FEniCSx, Firedrake, deal.II, Meep, QuTiP, OpenFOAM
  and so on) are short templates for partial differential equations,
  electromagnetism and quantum dynamics. They have no bearing on this
  integral and none is exercised by the tests.

`make full` runs that wider campaign.

## Citation and licence

Released under the [MIT licence](LICENSE). Citation metadata is in
[CITATION.cff](CITATION.cff); GitHub's "Cite this repository" button uses it.

The physics this builds on is in the papers listed in
[docs/references.md](docs/references.md), in particular Arkani-Hamed, Henn
and Trnka, *Nonperturbative Negative Geometries* (arXiv:2112.06956), and
Dixon et al., *Multi-Loop Negative Geometries* (arXiv:2605.28926).
