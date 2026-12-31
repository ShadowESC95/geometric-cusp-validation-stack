# Results and status

A one-page summary. The full table, with every qualification, is in the
[README](../README.md#status-at-a-glance); the proofs are in the documents it
links. "Reviewed" means internal reviews; no specialist has reviewed this
work.

## Proved (written proofs, reviewed internally)

- **The edge statement.** At a light-like edge the real integration region,
  with the Feynman $`-i0`$, maps to a path between the two lips of $`z=-1`$.
  The collinear singularity has jump $`-2\pi i\,M[F]`$ on the edge segment
  and none off it (GATE_6_CLOSURE).
- **The double pole $`4M[F]`$** of the dimensionally regulated integral, for
  the three benchmark weights and $`z^p`$, uniformly over the light-like
  square, by two routes: an explicit contour with a certificate verified in
  interval arithmetic (GATE_6_CONTOUR, GATE_6_BOUNDS), and the real
  Lorentzian domain, as four cusp-local terms, with no contour (CUSP_LOCAL_MODEL).
- **The single pole** of each edge piece and of the regulated integral.
- **Holomorphy of the two- and three-loop weights at $`z=-1`$**, the second as
  an exact identity in rational arithmetic.
- **Which weights the rule needs**: holomorphy on the principal strip; poles
  in two quarter strips change the answer by their residue, other sheets do
  not enter (a negative control set before the run).

## Exact (computer algebra)

- The one- and two-loop charts, forms and residues; the two-loop integrand
  from its inequalities; the region is not a positive geometry in the strict
  sense.
- Where the weights $`(1,1,2)`$ come from (the tie plane and the real
  structure), and one global resolved space: the octahedral blow-up of
  $`G(2,4)`$, smooth with normal crossings and no chart choices.

## The chain-level identity (Gate 6): open

The Lorentzian cycle is compared with four copies of the geometric cycle step
by step: from the contour to the keyhole chain (Proposition H, also at zero
Feynman regulator), the slices as one chain (Lemma S), the tubes at the
edges and cusps, the orientation, the sign against example 36, and weights
with branches at both ends (at $`\eta=0`$). The cusp caps are written out
(Lemmas H5″, H7), and the keyhole chain is absolutely integrable (Lemma S′).
In locally finite twisted homology of the complement the contour and the
keyhole chain are one class (Theorem L). A normal-crossings compactification
makes that class's regularisation unique for non-integer exponents
(Lemma C), and the reduced-space chains lift to the complement (Lemma P).
The passage to the later keyholes and the chain-level versions of the
steps proved as identities of integrals rest on one chain on the tube
boundaries:
- it is written for the edge piece $`0<\beta<1`$ (Lemma A‴);
- the piece $`-T<\beta<0`$ is $`T^\eta`$ times the first piece of the
  relabelled square, with $`T'=1/T`$ and $`L\to-L`$ (Lemma O). It is
  checked slice by slice and for the joins around $`(4,1)`$; the rest is
  inherited from the first piece at $`T'`$;
- the quarter claim of Proposition R that it uses is proved at real base
  points (it needs $`R_y\ge R_xR_Y`$) and at complex ones, with
  $`R_x\le0.1`$, $`R_x^2A_1\le R_Y`$ and $`c_1\ge2.4R_Y`$ (Lemma Q).

Each was reviewed internally, with corrections. The tameness of the keyhole
chain is also given (GATE_6_GLOBAL section 7). Corollary D gives
$`\langle\operatorname{reg}(K+F_0),\Omega\rangle=\int_K\Omega`$ on Lemma
S′'s range by deforming the exponents by a monomial in the four cones and
the mass, and continuing back (Propositions D and D′). The divisors that
the chain's closure meets are listed in Lemma B, the normal crossings are
checked with Singular for every $`T>0`$, and the deformation is an exact
linear programme. The regularising cycle is constructed in the relative
form this needs, through the real oriented blow-up (Proposition RB), and
the continuation in $`p`$ uses its holomorphy in the exponents. Both were
reviewed internally, with corrections (RB twice); one registered test of
the first review failed its ratio rule, and is kept. None of this needs
the rows below. An internal review of the whole assembled argument (run 41) finds three pieces missing,
none known to fail:
- the decomposition with Proposition A″'s tube-local corner chains, since at the near ends the corner chains
  with tails meet a cone for the full integrand;
- the target as an identity of chains, since the tori are not twisted cycles for $`\eta\ne0`$;
- avoidance at complex base points in Lemma M's chart next to $`(3,4)`$, with explicit bounds.

Since then (runs 43 and 44): the third is closed by Lemma Q′ (reviewed internally). A restatement of the first two
was drafted (Proposition K). Its internal review found the form right and the proof not yet valid: Lemma T2 must
be applied chart by chart, the remainder must be listed once, and the radii need explicit conditions. It also
found that the $`\alpha`$-chart and part 1 of R and R′ need explicit bounds, as piece 3 did; these are now Lemma Q″
(run 45, reviewed internally), and a test of the outer stage chart by chart passes (run 46). Run 44 confirms the known
double-pole coefficient on 20 new cases; it is a consistency check and cannot see pieces 1 and 2. The revised
restatement (run 47; review 48 accepted it with changes and lists three blockers) passes the test at fixed $`\eta`$
with every row of the remainder computed separately: at four cases its rows sum to the edge piece to
$`2.2\times10^{-9}`$ relative or better, before the regulator limit (run 48b). A first run failed at $`10^{-4}`$ on the
radial rule of one row and is kept (run 48). Review 49 confirmed the pass and corrected the text drafted for the three
blockers. That the rows cover the chain exactly once, and the bounds of the rows, now have written proofs. Reviews 50 and
51 accepted them with changes, and the radii are certified for both edge pieces at three squares. The run is a numerical
test, not a proof, and the restatement is not yet a proof: the lift of the inner stage needs a fresh review, and the
chains on which the form vanishes must be checked one by one (GATE_6_PROOF section 6). Every box of
the interval covers was rechecked with a second engine (Arb), with the same decisions (run 42).

The normalisation from the contour functional to $`\Gamma_{\rm cusp}`$ is now derived from the definitions
([NORMALISATION](NORMALISATION.md); reviewed internally): the constant $`-8`$ follows at one loop without using
$`\Gamma^{(1)}=4`$, and the $`1/L`$ from two loops on is the imported scaling $`\epsilon\to L\epsilon`$. Lemma
E1 there gives the double pole for any exponents of the four edges, confirmed by sector decomposition; that the inner loops
produce the exponent $`L\epsilon`$ is proved only for $`L=2`$, next to a cusp and for positive invariants (Lemma H2), and is still imported. The page
records printed equations that disagree with the rest of their own paper: arXiv:2112.06956 (v1) eq. (2.10) (a
factor 4; its own resummed trees satisfy $`-8`$), (2.9) (a sign) and (1.14) (a factor $`\pi`$), and
arXiv:2605.28926 eq. (2.30) (a sign). Two repository texts had copied the latter's sign; the code was right.

Also still missing:
- by the earlier route, in the tameness of the remainder, six rows of Proposition W′ that are
  argued rather than checked, the J2 faces among them ($`F_0`$'s terms at
  $`I`$ are counted, and its corners with $`Y`$ near $`P_0`$ added). The
  rest is Lemma W and Proposition W for
  the solid chains, and Lemma V and Proposition W′ for the faces, the
  chain on the tube boundaries, $`F_0`$ and the faces at $`\beta=0`$, for
  $`-1<p<0`$, continued in $`p`$ (reviewed internally, with corrections;
  W′ also corrects Proposition W's action at $`Y`$). For weights other than
  $`z^p`$ with a strip wider than $`2\pi+4e`$ plus Proposition H's margin,
  which include the benchmark weights and the three-loop weight,
  Proposition F gives the decomposition as an identity of periods over the
  same chains, superposed from powers (reviewed internally, with
  corrections);
- at $`\eta\ne0`$, nothing for the conclusion. An explicit bound on
  $`R_r`$ is not given and not needed: the conclusion is a statement about
  classes, and any $`R_r`$ below the bound that exists serves.
  - Each regularised corner chain is $`c_c`$ times a tube over the
    geometric cycle in the resolved coordinates (Lemma T3).
  - That tube is joined to example 36's at all three ends, the caps
    included: a translation, then a straight homotopy of degree 2 (the
    fold).
  - That the homotopy avoids the divisors is proved for small $`R_r`$
    (Lemma T3, part 6).
  - For weights holomorphic only near the segment, the compact identity
    at each corner is Lemma T4. On the closed bidisc $`L`$ stays within
    an explicit $`O(\sqrt{R_Y})`$ of the segment. The closed corner chain
    is not defined for them.

  Both lemmas were reviewed internally, with corrections.

The Baikov frame (GATE_6_PROOF): Lemma P's reduced space is the Baikov
space, so the reduced chains are twisted chains there, and
$`(e^{2\pi i\eta}-1)^2`$ times a regularised corner chain is a twisted cycle
that equals the torus at $`\eta=0`$. At $`\eta=0`$ the forms $`z^{p-1}w`$,
$`z^pw`$, $`z^{p+1}w`$ span one class,
$`z^qw=(M[z^q]/M[z^{p+1}])\,z^{p+1}w`$ (integration by parts over finite
fields, at three choices of $`p`$ and $`t`$). Proposition S proves this for
every $`q\in p+\mathbb Z`$. At $`D=4`$ the stabiliser of the null square in
the conformal group makes $`F(z)\,w`$ exact away from $`z=-1`$, with
primitive $`P^{-1}\mathcal F(z)\,\eta_H`$, $`\mathcal F'=F/z`$. Here $`z=-1`$ is
the pair of light cones of the two quadruple-cut points. So a compact cycle
on which $`\mathcal F`$ is single-valued sees the weight only through
$`\mathcal F`$ over $`z=-1`$, and $`M[F]`$ is the difference of its two
principal values there. At first order in $`\eta`$ (Proposition S′),
$`u_q/\eta`$ is an explicit form, and the dependence found by the review
reduces to the exactness of one form at $`\eta=0`$. Integration by parts
certifies that exactness. It is explained by cycles: every corner torus
annihilates the form, by the residue mechanism, and the hard-region cycle
(below) fixes its coordinate on the one window class no torus sees. Every window
form has at most a double pole at $`\eta=0`$ (a pinch count of its
Mellin–Barnes form, transported by the box identity), so at the double pole
the identities for $`z^{p\pm1}`$ follow from the one for $`z^p`$. The two
extra classes the window finds at $`\eta=0`$ are $`\sigma_az^{p+1}w`$, with
$`\sigma_a`$ the conformal factors of the two scaling generators. They come
from two classes of $`H^3`$ at $`\eta=0`$, shown by explicit 3-cycles
(Proposition J). They are genuine classes: the corner tori are compact
cycles at $`\eta=0`$ on which they have nonzero periods. For $`2\eta\notin\mathbb Z`$ and every $`p`$ the
cohomology is concentrated in degree 4 with dimension 3 (Proposition K: the
local system is acyclic near the hyperplane at infinity, whose monodromy is
$`e^{-4\pi i\eta}`$; exact data), and so it is for $`\eta\in\tfrac12+\mathbb Z`$
and $`p\notin\mathbb Z`$ (Proposition K′: there the twist of $`G`$ is trivial,
and the three classes are residues at infinity; exact data and a registered
finite-field test). So, for $`p\notin\mathbb Z`$, $`H^4`$ has dimension 3 off the
integers, and jumps at $`\eta=0`$. There, after the double cover
$`w^2=16G`$, $`H^1=0`$, $`\dim H^2\le1`$ and $`5\le\dim H^4\le20`$
(Proposition M, part 15); a registered finite-field test at eight points,
with the good reduction that part 17 proves at the integers (Proposition GR),
gives $`h^2=1`$ and $`h^4=h^3+2`$ there (Lemma E);
$`(h^2,h^3,h^4)=(1,3,5)`$ is conjectured. The holomorphic families
of compact cycles form a free lattice of rank 3 that the torsion annihilates,
so the dimension there is at least 5. At $`(s,t,p)=(-1,-3,\tfrac14)`$ it is
exactly 5 (Proposition N, part 16): Singular's localisation and Gröbner basis,
then the last step of the Oaku–Takayama integration as exact linear algebra
(ranks at three primes, the kernel lifted to $`\mathbb Q`$ and checked against
all 421 353 relations; four controls of dimension 3 passed). With one
finite-field sum, part 17 then gives $`(h^2,h^3,h^4)=(1,3,5)`$ there (Theorem P). By
semicontinuity in the monodromy and Lemma L, it is then 5 at $`t/s=3`$ for all
but finitely many $`p`$ modulo 1. The same computation gives 5 at $`(-1,-3,\tfrac13)`$ and
$`(-1,-2,\tfrac13)`$, so also at $`t/s=2`$ for all but finitely many $`p`$ modulo 1. The
dimensions at the integers do not depend on $`t/s`$ (Proposition LT, part 18; reviewed internally, with corrections), so
this holds at every square, and $`(1,3,5)`$ at $`p=\pm\tfrac14,\pm\tfrac13`$ at every square. No second program has confirmed the value at $`\eta=0`$: the
cross-checks registered for it did not finish. The part
of each period analytic at $`t=0`$ is the period of one such family, and
among the window's classes it sees only $`z_1z_2\,z^pw`$. So that form is not
exact at $`\eta=0`$, and the five window classes are independent (a
registered exact test on 91 forms passed). In the saturated frame,
the necessary condition that the class identity of condition 2 imposes at
the double pole, in one direction the power forms cannot see, is satisfied.
The subleading Mellin–Barnes coefficients equal the corner tori's periods of
the explicit forms $`v_q`$, to a few $`10^{-9}`$ at two points and in closed
form. This re-expresses the two end terms of CUSP_LOCAL_MODEL section 11.
The other hidden direction adds no condition at the double pole. With the
torsion, $`z^{p+1}w`$, $`v_p`$ and $`z_1z_2\,z^pw`$ span the window's classes
at $`\eta=0`$, and both sides vanish on the last. $`v_{p-1}`$ and $`v_p`$ are
independent in the full cohomology at $`\eta=0`$. All parts were reviewed
internally, with corrections. So no frame of cycles
stays a basis against the three forms, and the double poles of their periods
alone cannot replace the chain-level route (at each fixed $`\eta\ne0`$ their
full periods do determine the class). With the hard-region cycle as the
third direction, the double poles of $`v_{p-1}`$, $`v_p`$ and
$`z_1z_2\,z^pw`$ do imply the class identity of condition 2, under one
hypothesis on the tube families: that their near and far sums are
holomorphic families of compact cycles whose values at $`\eta=0`$ are the
corner-torus sums (GATE_6_PROOF, part 13, Theorem C; reviewed internally).
That hypothesis is open, and as stated it is not well posed at the near
ends: the tails of the near-end chains meet the far propagator's divisor
(GATE_6_PROOF, part 13, item 5). The chain-level form is still missing.
Without the hypothesis, the leading coefficient of the class is fixed
wherever $`\dim H^4(0)=5`$, so at the points of part 16 (Proposition T\*,
reviewed internally).

With a timelike diagonal, one edge piece is not treated as a chain. Its end field is now continuous (Lemma
H6′, with Lemma C′), and the region $`s<0<t`$ is the relabelled $`s>0>t`$ (Lemma MP); both were reviewed
internally twice. Lemma TR rotates the slice base so that the pinch is separated and the edges are kept (reviewed
internally, with corrections). At positive displacement $`\varepsilon`$ it gives a chain, homotopic to the real domain, for $`z^p`$
with $`|\operatorname{Re}p|<1-2\eta`$ (Proposition TR; reviewed internally, with corrections). The limit $`\varepsilon\to0`$ and the
comparison with the geometric cycle are not done. The ledger is in GATE_6_PROOF section 6.

## Checks that do not go through the argument

A numerical integral over the contour itself; the regulated box from
pySecDec; Arb enclosures of the reference values; a uniform mass as a second
regulator.

A side note, not used by the argument, collects what is known of the error of a finite Feynman $`i\varepsilon`$ at the cusp
([REGULATOR_SPECTRUM](REGULATOR_SPECTRUM.md)).

The physical scale ([PHYSICAL_SCALE](PHYSICAL_SCALE.md)) is positioning,
not a result: the parts of highest transcendental weight of the QCD cusp
through three loops equal the known N=4 coefficients exactly, and an
electroweak example gives the leading Sudakov suppression of the amplitude
at 250 GeV, 1 TeV and 3 TeV (1.1 %, 5.5 %, 11 %; about twice that in the
cross-section; leading log only). One registered tolerance failed (the
constant of the massive-exchange triangle, P5′).
