# Research plan

The original plan (experiments A to H) and what became of each, then the
current plan. The cusp work (B to F) grew into the contour and chain-level
programme of the GATE_6 documents; G and H belong to the wider campaign and
were not pursued beyond sandboxes.

## The original experiments and their outcome

| Experiment | What it asked | Outcome |
| --- | --- | --- |
| A. Amplituhedron pushforward | Push the positive Grassmannian forward to $`Y=CZ`$ and look at its support | Sampler built and tested by the sign-flip characterisation (agrees with linear programming at $`k=1`$). A sandbox: no result about the cusp depends on it |
| B. One-loop boundary blow-up | In the chart $`AB=\begin{pmatrix}1&x&0&-y\\0&z_0&1&w\end{pmatrix}`$, blow up $`y=w=0`$ with $`y=\rho\eta`$, $`w=\rho`$ | Done, exact: a simple radial pole with residue $`1/(x\eta z_0)`$, and $`z=\eta z_0/x`$ |
| C. Strict cusp chart | Is the tangential coordinate along the strict line the contour variable? | No: the ordinary blow-up of the strict line has zero radial residue. The weighted blow-up $`(1,1,2)`$ has a nonzero residue and $`z`$ as a coordinate; why those weights is now derived (the tie plane and the real structure) |
| D. Linking contour | Is $`\oint d\eta/\eta=\oint dz/z`$ evidence that the circle is a linking cycle? | No: the relation is immediate from $`z=\eta z_0/x`$ and is not evidence for any identification. The real question, where the circle comes from, is answered by the edge statement (GATE_6_CLOSURE) |
| E. Two-loop collective scaling | The radial power of the two-loop integrand under $`y_i,w_i\sim\rho`$ | Done, exact: $`\rho^{-4}`$, a logarithmic radial pole; the 24 orders of iterated residues give four distinct values, so one-loop residues do not factorise |
| F. Contour benchmark | The circle means of the finite weights against known coefficients, without using $`\Gamma_{\rm cusp}`$ as input | Done: $`\Gamma^{(1)},\Gamma^{(2)},\Gamma^{(3)}`$ reproduced from the published weights |
| G. Matrix substrate | Langevin sampling of a bosonic Yang–Mills matrix integral | A sandbox (`matrix_model.py`); no fermions, not the IKKT model; no link to the cusp results |
| H. Downstream layers | Export to PDE, electromagnetic, quantum and materials codes | Not pursued; the adapters in `external/` are templates |

## The current plan

The aim is the chain-level identity between the Lorentzian integration cycle
and four copies of the geometric cycle (Gate 6, condition 2). What is in
place and what is open is the ledger of [GATE_6_PROOF](GATE_6_PROOF.md)
section 6.

**The main line.** Four results are where the work may be new, and they come first:
- **A.** The explicit Lorentzian contour, with its interval-arithmetic certificate
  ([GATE_6_CONTOUR](GATE_6_CONTOUR.md)). Rechecked box by box with a second interval engine, Arb (run 42).
- **B.** The chain-level homology from the Feynman cycle to the tube over the weighted-blow-up cycle, for
  spacelike diagonals, the weights $`z^p`$ and dimensional regularisation: items 1 to 5 below. The review of
  the assembled argument (run 41) names three pieces still missing. The third is closed (Lemma Q′, run 43).
  The first two have a reviewed draft with four errors to correct (review 44). The explicit bounds that review
  asked for in two more charts are Lemma Q″ (run 45), and run 46 checks the outer stage chart by chart. The corrected
  Proposition K (run 47) has certified radius conditions. Review 47 found rows and hypotheses still missing,
  now added. Review 48 accepted the revision with changes and lists three blockers. The test at fixed $`\eta`$
  that computes every row of the remainder passes at four cases to $`2.2\times10^{-9}`$ (run 48b; the failed first
  run, run 48, is kept). Review 49 confirmed the pass and corrected the text drafted for the blockers. The tiling now has a
  drafted proof and a test. Review 50 accepted both with changes; two were necessary, and they corrected a condition in
  Lemma M and a decay rate in Proposition R. The row bounds are now written; review 51 accepted
  them with changes, and found that the radii had been certified for one of the two edge pieces only. They are now
  certified for both. Next: the lift of the inner stage, and the chains on which the form vanishes, one by one.
- **C.** The phase bound $`|\arg z|\le2\pi+0.1908`$ with a timelike diagonal, in interval arithmetic for a
  suitable contour at each square ([GATE_6_PHASE](GATE_6_PHASE.md)). Rechecked with Arb (run 42).
- **D.** The dimensions of the twisted cohomology at $`\eta=0`$, from finite-field point counts and good
  reduction (GATE_6_PROOF, *The Baikov frame*, parts 15 to 17).

The physics numbers ($`\Gamma^{(1)}`$ to $`\Gamma^{(3)}`$, the double pole $`4M[F]`$, the box) reproduce known
results and serve as checks. None of A to D has been read by a specialist (item 8).

The open steps, roughly in the order they depend on each other:

1. **The lifts.** Done for what is needed: Theorem L makes the lifts of the
   contour and its homotopies unnecessary, and Lemma P lifts the reduced
   chains to $`X'=\{(x_0,m^2)\}`$. The steps proved only as identities of
   integrals are chain identities apart from the tube boundaries (Lemma J,
   Proposition P′), and the chain $`C_{\rm tube}`$ on the tube boundaries,
   which joins A″'s loop to R's keyhole, is written for the edge piece
   $`0<\beta<1`$ (Lemma A‴). The piece $`-T<\beta<0`$ is the first piece
   of the relabelled square (Lemma O). The quarter claim of Proposition R
   is proved at real base points (it needs $`R_y\ge R_xR_Y`$) and, with
   $`R_x\le0.1`$, $`R_x^2A_1\le R_Y`$ and $`c_1\ge2.4R_Y`$, at complex
   ones (Lemma Q; reviewed internally, with corrections). Still open (run 41): the decomposition must use
   Proposition A″'s tube-local corner chains, since at the near ends the corner chains with tails meet
   $`x_{04}^2=0`$. The complex base points in Lemma M's chart next to $`(3,4)`$ now have explicit bounds (Lemma Q′,
   run 43). Those in the $`\alpha`$-chart and in part 1 of R and R′ now do too (Lemma Q″, run 45).
2. **The keyhole chain as a chain.** Its absolute integrability is done
   (Lemma S′). The passage to the keyholes of the later propositions is a
   homotopy at each base point (Proposition P′), and one chain for each
   edge piece (Lemma A‴, Lemma O); the rest is item 1.
3. **The cusp-cap estimate** of Proposition H at zero Feynman regulator:
   written out (Lemmas H5″, H7), with the side of the line tube now checked
   numerically at $`x_2`$; a specialist check remains.
4. **The tameness of the remainder** at the keyhole chain's ends (at
   infinity, along the cone of $`x_3`$, at $`\rho\to0`$). The twisted local
   system and non-resonance are done (Lemmas C and P). Lemma W and
   Proposition W give it for the solid chains, for $`-1<p<0`$, continued
   in $`p`$ as $`\langle\operatorname{reg}K,\Omega\rangle=\int_{K'}\Omega`$
   (reviewed internally, with corrections). Lemma V and Proposition W′
   give the faces, $`C_{\rm tube}`$, $`F_0`$ and the faces at $`\beta=0`$
   (reviewed internally, with corrections). Six rows of W′ are argued
   rather than checked, the J2 faces among them. Corollary D
   (GATE_6_GLOBAL) now gives the tameness of $`K`$ without them, by
   deforming the exponents (Proposition D; reviewed internally, with
   corrections). The regularising cycle, in the relative form it uses, is
   constructed through the real oriented blow-up (Proposition RB, with
   Proposition D′; reviewed internally twice, with corrections).
   $`F_0`$'s terms at $`I`$ are counted. Proposition F carries the
   decomposition, as an identity of periods over the same chains, to
   weights holomorphic on a strip wider than $`2\pi+4e`$ plus Proposition
   H's margin (the benchmark weights and the three-loop weight).
5. **The identification at $`\eta\ne0`$**, for the lifted regularised
   local chains of Lemma P (at $`\eta=0`$ both ends are done, for both
   diagonals spacelike, also for weights with branches). Lemma T3: each is
   $`c_c`$ times the tube over the geometric cycle in the resolved
   coordinates, modulo chains with at most simple poles. Example 36's own
   tube is joined to it at all three ends, the caps included; the
   avoidance conditions of that homotopy are proved for small $`R_r`$
   (Lemma T3, part 6; reviewed internally, with corrections). For
   weights holomorphic only near the segment, the compact identity at
   each corner is Lemma T4 (reviewed internally, with corrections). An
   explicit bound on $`R_r`$ is not needed: the conclusion is a statement
   about classes, and any $`R_r`$ below the $`R_0`$ of part 6 serves. Run 41: since the tori are not twisted
   cycles for $`\eta\ne0`$, the conclusion must be stated as an identity of chains,
   $`\pi_*\Sigma=\sum_cc_cT_c+R+\partial W`$, with $`R`$'s period at most a simple pole.
6. **A timelike diagonal** as chains. Lemma TR rotates the slice base so that the pinch is separated and the edges
   are kept, with a bounded slope in $`\alpha`$. At $`\varepsilon>0`$ the chain and its homotopy to the real domain
   are done (Proposition TR). Next: $`\varepsilon\to0`$ near the edges and the lines over the marked points; the poles in
   $`\eta`$; the comparison with the geometric cycle. With the earlier end field: the Stokes step, integrability, and Lemma H6's conditions with
   constants; or the uniform-mass route with its limit $`M\to0`$. The continuous end field is done (Lemma
   H6′, with Lemma C′; reviewed internally twice). The region $`(-,+)`$ reduces to $`(+,-)`$ (Lemma MP).
7. **Five points**: the edge statement and the cusp units should carry over
   cusp by cusp. A first test that could fail: the edge jump of the two-loop
   pentagon function (Chicherin and Henn, arXiv:2204.00329) against
   $`-2\pi i\,M[\bar F^{(1)}]`$.
8. **A review by a specialist.**

A side route, the period matrix in Baikov variables, was tried as a check of
the class statement (GATE_6_PROOF, "The Baikov frame"). The map from the
reduced chains and the tube as a twisted cycle are in place. But at
$`\eta=0`$ the three power forms span one class,
$`z^qw=(M[z^q]/M[z^{p+1}])\,z^{p+1}w`$, so the double poles of periods
against them cannot certify the class identity. Proposition S explains why: at $`D=4`$ the
stabiliser of the null square makes $`F(z)\,w`$ exact away from $`z=-1`$, and
$`M[F]`$ is the difference of the primitive's two principal values there. A
basis that stays a basis at $`\eta=0`$ needs forms divided by $`\eta`$ and by
$`\eta^2`$: an internal review found that the power forms have index
$`\eta^3`$ in such a frame. The class statement would then involve the
subleading terms of the power periods; that is not done. At first order,
Proposition S′ makes $`u_q/\eta`$ explicit and reduces the review's
dependence to the exactness of one form at $`\eta=0`$ (certified by
integration by parts, and explained by cycles: the corner tori and the
hard-region cycle). The window's torsion at $`\eta=0`$
comes from two classes of $`H^3`$ that exist there (Proposition J). It is
genuine: compact cycles at $`\eta=0`$ pair nonzero with it. It is a jump: for $`2\eta\notin\mathbb Z`$ the
cohomology is concentrated in degree 4 with dimension 3 (Proposition K,
from the non-resonance at infinity), and so it is for $`\eta\in\tfrac12+\mathbb Z`$
when $`p\notin\mathbb Z`$ (Proposition K′, where the twist of $`G`$ is
trivial). So off the integers there is no jump. At $`\eta=0`$ the dimension is
between 5 and 20 (part 15), and the finite fields suggest 5. The holomorphic families of
compact cycles form a free lattice of rank 3 that the torsion annihilates,
so the dimension at $`\eta=0`$ is at least 5; its exact value is open. The
part of each period analytic at $`t=0`$ is the period of one such family,
which sees $`z_1z_2\,z^pw`$: that form is not exact at $`\eta=0`$. In the saturated frame, the necessary
condition of the class identity at the double pole is satisfied in one of
the two hidden directions (to a few $`10^{-9}`$ at two points). The other
adds no condition there: modulo $`z^{p+1}w`$, $`v_p`$ and the torsion it
is a nonzero multiple of a form on which both sides vanish. With the
hard-region cycle as the third direction, these double poles imply the
class identity of condition 2, under one hypothesis on the tube families
(GATE_6_PROOF, part 13, Theorem C). That hypothesis is open, and as stated
it is not well posed at the near ends (part 13, item 5). Where
$`\dim H^4(0)=5`$ the leading coefficient of the class identity holds
without it (Proposition T\*). The chain-level form remains.

Every new step is prototyped outside the repository first, with its pass
criteria written down before it is run (see
[RESEARCH_PROTOCOL](RESEARCH_PROTOCOL.md)).
