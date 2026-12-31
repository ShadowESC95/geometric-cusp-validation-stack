# Gate 6: the two cycles on the line of log z

**Status.** [GATE_6_PROOF.md](GATE_6_PROOF.md) asks whether the geometric
cycle and the Lorentzian Feynman cycle are the same as chains: a comparison
chain between them, with every face controlled. **This document does not
settle that.** What it proves:

- **Theorem G** (sections 1 to 6). After push-forward to $`L=\log z`$ the
  two cycles define the same functional on holomorphic weights, in the
  leading infrared term, at every light-like square and with a rate. It is
  Theorem U of [GATE_6_BOUNDS.md](GATE_6_BOUNDS.md) restated, with two
  elementary lemmas (G1, G2) and one piece of bookkeeping (G3). An earlier
  draft claimed more: that this settles the global question, and that no
  chain between the two cycles can exist. A review found both claims
  unsupported and the second false; they are withdrawn.
- **The comparison as chains, step by step** (section 7):
  - *Cusp-local model.* The Lorentzian chain on a slab through the cusp is
    homologous to a regularised chain whose leading part is a compact chain
    around the two exceptional divisors, with the period of the capped cycle
    at $`\eta=0`$.
  - *Full integrand, in tubes around the edges.* The keyhole chain of an
    edge piece is homologous to three regularised corner chains plus chains
    with at most one circle; the compact chains are tubes over the geometric
    cycle (exactly at the near end, Proposition T‴; to leading order at the
    far end, Proposition T⁗); the three corner terms account for the whole
    double pole of the edge piece.
  - *Outside the tubes.* One divisor at a time, with the circle of the
    keyhole kept where it cannot be shrunk (Propositions R and R′ with
    Lemma M; reviewed, with corrections); the faces reproduce the exact
    single pole of the edge piece.
  - *From the contour $`\Sigma`$ to the keyhole chain* (spacelike diagonals,
    $`0<\eta<\tfrac12`$). A homology in the sense of Proposition H, relative
    to the edges and the null lines through the cusps along $`p_1`$: at
    fixed $`\varepsilon`$, then $`\varepsilon\to0`$ on the integrals
    (Lemmas H1 to H4, reviewed, with corrections). The null field vanishes
    at the cusps; without that, the earlier construction has a genuine zero
    within $`10^{-11}`$ of $`x_3`$. Also written at $`\varepsilon=0`$
    directly (Lemmas H2″, H5, H5′ and Proposition H at $`\varepsilon=0`$), with
    tubes whose face integrals tend to zero along sequences of radii;
    reviewed internally, with corrections (Lemma H2″ repairs an error found by review 57; review 58, by another reviewer, confirmed the repair). The faces next to the
    cusps are written out (Lemmas H5″ and H7; reviewed internally twice).
  - *The slices as one chain* (Lemma S; with Lemma S′ the keyhole chain is
    absolutely integrable), and *one class* (Theorem L: in locally finite
    twisted homology the contour, the end chain and the keyhole chain plus
    a vertical face are one class). A normal-crossings compactification of
    the complement makes the regularisation unique for non-integer
    exponents (Lemma C), and the reduced-space chains lift to the
    complement (Lemma P). With them the decomposition into corner chains
    follows under two stated hypotheses.
    *the null lines* (Lemma N) and *their junctions with the cusps*.
  - *Tameness of the keyhole chain* (Corollary D, with Propositions D′ and
    RB). $`\langle\operatorname{reg}(K+F_0),\Omega\rangle=\int_K\Omega`$ on
    Lemma S′'s range ($`p\notin\mathbb Z`$), by deforming the exponents
    and continuing back, so the six rows of W′ that are argued are not
    needed for it. The regularising cycle is constructed in the relative
    form this needs, through the real oriented blow-up, with no circle
    actions. Reviewed internally, with corrections (Proposition RB
    twice); a registered corner test of the review failed its ratio rule
    and is kept.
  - *Orientation and the sign against example 36.* Each compact torus covers
    the tube once; the near-end compact chain is $`+1`$ times example 36's
    oriented tube in the fourth homology of the complement of the four
    cones, at $`\eta=0`$; and, for weights with branches, as classes on the
    cover where $`\log z`$ is single-valued, at both ends of an edge piece
    (both diagonals spacelike).
- **The three pieces found missing by run 41** (an internal review of the whole assembled argument for spacelike diagonals) are supplied:
  1. Lemma P's decomposition used closed corner chains with tails, which at the near ends do not exist for the full integrand. It is restated with Proposition A″'s tube-local corner chains.
  2. The target is stated as an identity of locally finite chains, $`\pi_*\Sigma=\sum_cc_c\tilde T_c+R^\sharp+\partial W`$, with $`\int_{R^\sharp}`$ having at most a simple pole. The tori are not twisted cycles for $`\eta\ne0`$, so
     no statement about their classes is made there.
  3. Avoidance at complex base points in Lemma M's chart next to $`(3,4)`$ is Lemma Q′; two more charts are Lemma Q″.

  Items 1 and 2 are Proposition CH, on its own page: [GATE_6_CHAIN](GATE_6_CHAIN.md). It is proved for every square with $`\tfrac14\le T\le4`$, $`z^p`$ and both diagonals spacelike, conditional on the internally reviewed results that page lists. The history, with the failed runs and what each review changed, is in GATE_6_PROOF section 6.
- **Open** (the ledger of GATE_6_PROOF section 6): condition 2 as stated there, squares outside $`\tfrac14\le T\le4`$, and a timelike diagonal.

  Lemma P's hypotheses are given by Proposition P′ and Lemmas A‴, O and Q, and the identification
  at $`\eta\ne0`$ by Lemma T3, for weights holomorphic on a strip. The periods do not need Proposition W′'s
  six argued rows.

  With a timelike diagonal, a candidate chain
  over a rotated transverse base resolves the pinch but is not proved. Its
  end field is now continuous (Lemma H6′, with Lemma C′; reviewed
  internally twice). The Stokes step, integrability and Lemma H6's
  conditions with constants are not done (end of section 7).
  A second construction gives a chain at positive displacement, homotopic to the real domain (Proposition TR).
  The region $`(-,+)`$ is the relabelled $`(+,-)`$ (Lemma MP).

In all three kinematic regions the Lorentzian side rests on the
computer-verified certificate of [GATE_6_CONTOUR.md](GATE_6_CONTOUR.md).
The reviews are internal; nothing here has been read by a specialist.

Code: `geocusp.solver.global_equivalence`,
`python -m geocusp.solver equivalence`.

## 1. The two cycles and where they live

- The geometric cycle $`C`$ of [GATE_6_FUNCTIONAL.md](GATE_6_FUNCTIONAL.md)
  section 1 is three-dimensional and carries the weighted-divisor residue
  $`\omega=2\,da\wedge du\wedge dv/[a(a-uv)]`$. By the dictionary of
  [GATE_6_CLOSURE.md](GATE_6_CLOSURE.md) section 3 the coordinates
  $`(a,b,c,d)`$ are coordinates of the insertion point $`x_0`$ near a cusp
  in four dimensions, and $`C`$ lies on the exceptional divisor $`E`$ of
  the weighted blow-up of position space along the edge: $`a`$ is the
  position along the edge, $`\theta`$ the transverse angle, and the
  radius of the blow-up carries the collinear logarithm, whose residue is
  $`\omega`$.
- The Lorentzian cycle $`\Sigma`$ is the real domain of $`x_0`$ displaced
  by $`iV`$ (GATE_6_CONTOUR), in $`D=4+2\eta`$ dimensions, with the form
  $`\Omega_\eta=d^Dx_0/(-i\pi^{D/2}\prod_ix_{0i}^2)`$.

So in $`D=4`$ both cycles can be placed in one space, the blow-up, and a
comparison chain between the tube over $`C`$ and $`\Sigma`$ can be
formulated there. GATE_6_CLOSURE sections 3 and 6 set this up. It
identifies the factor in $`z`$ and the compact angle $`\theta`$, and calls
the remaining factor, the circle $`|a|=R`$ against the real line of
$`a`$, "an interpretation, not a proved equality of chains". That chain
is not constructed here either.

What is done here is less. The weight $`F`$ enters both integrals only
through $`z`$, so both can be pushed forward by $`L=\log z`$ to the
strip

```math
S_W=\{L:\ |\operatorname{Im}L|<W\},
```

with the two points $`\ell_\pm=\pm i\pi`$ marked, the two lips of
$`z=-1`$ on the principal sheet. This is weaker than what GATE_6_PROOF
section 6 asks: $`S_W`$ is not a resolved complement of the polar
divisor, and a push-forward forgets everything but $`z`$. Weights are
functions $`f(L)=F(e^L)`$ holomorphic on $`S_W`$ with polynomial growth,
the class of GATE_6_BOUNDS Lemma 3. Write $`\gamma_0`$ for the segment
from $`\ell_-`$ to $`\ell_+`$, the unit circle of $`z`$.

## 2. The geometric cycle on the strip

**Lemma G1.** The push-forward of $`(C,\omega/(2\pi i)^3)`$ by
$`L=\log z`$ is the segment $`\gamma_0`$ with the form $`dL/2\pi i`$:
for every continuous $`F`$,
$`(2\pi i)^{-3}\int_CF(z)\,\omega=(2\pi i)^{-1}\int_{\gamma_0}f(L)\,dL`$.

*Proof.* On $`C`$, with $`a=Re^{i\alpha}`$, $`z=e^{i\phi}`$ and the fibre
angle $`\theta`$, the form $`\omega`$ pulls back to the constant
$`-2i\,d\alpha\,d\phi\,d\theta`$ on $`0\le\alpha<2\pi`$, $`-\pi<\phi<\pi`$,
$`0\le\theta<\pi`$ (GATE_6_FUNCTIONAL section 2). Integrating over
$`\alpha`$ and $`\theta`$ gives $`-4\pi^2i\,d\phi`$, and
$`-4\pi^2i/(2\pi i)^3=1/2\pi`$. With $`L=i\phi`$, $`d\phi/2\pi=dL/2\pi i`$.
$`\blacksquare`$

**Lemma G2 (the period depends only on the lips).** Let $`f`$ be
holomorphic on $`S_W`$, $`W>\pi`$. For every rectifiable path $`\gamma`$
in $`S_W`$ from $`\ell_-`$ to $`\ell_+`$,

```math
\frac1{2\pi i}\int_\gamma f(L)\,dL=\frac1{2\pi i}\int_{\gamma_0}f(L)\,dL=M[F].
```

*Proof.* $`S_W`$ is simply connected and $`f\,dL`$ is closed, so the
integral depends on the ends of $`\gamma`$ only. On $`\gamma_0`$ it is
the circle mean. $`\blacksquare`$

In other words: $`H_1(S_W,\{\ell_-,\ell_+\};\mathbb Z)\cong\mathbb Z`$,
generated by the class $`[\gamma]`$ of any path between the lips, and the
geometric period is the pairing of that generator with $`f\,dL/2\pi i`$.
The unit circle is one representative. This is Cauchy's theorem and adds
nothing to the circle mean; the solver integrates a polynomial weight
along three paths and finds the same number to $`10^{-24}`$.

## 3. The Lorentzian cycle on the strip

On $`\Sigma`$, away from the four edges, $`\log z`$ is a continuous
function with $`|\operatorname{Im}\log z|\le\Phi`$, where
$`\Phi\le2\pi+4e`$ with spacelike diagonals (GATE_6_CONTOUR
Proposition 6) and $`\Phi\le2\pi+0.1908`$ with a timelike diagonal
([GATE_6_PHASE.md](GATE_6_PHASE.md)). The
regulated form is absolutely integrable on $`\Sigma`$ with the weight
$`|z|^{\pm\sigma}`$ for $`\sigma<\eta`$ (GATE_6_CONTOUR Lemma 8′).

**Lemma G3.** In units $`|t|=1`$, for $`0<\eta<\tfrac12`$ the push-forward

```math
T_\eta=(\log z)_*\big(\eta^2st\,\Omega_\eta\big|_\Sigma\big)
```

is a complex Borel measure on the closed strip
$`|\operatorname{Im}L|\le\Phi`$ with
$`\int e^{\sigma|\operatorname{Re}L|}\,d|T_\eta|<\infty`$ for
$`\sigma<\eta`$. For $`f`$ in the class of Lemma 3 with $`W>\Phi`$,
$`\langle T_\eta,f\rangle=\eta^2st\,I_\eta[F]`$, and $`T_\eta`$ is
determined as a functional on that class by its values on the
exponentials, $`\langle T_\eta,e^{pL}\rangle=u_\eta N_\eta(p;s/t)`$ for
$`|\operatorname{Re}p|<\eta`$.

*Proof.* The first two statements are the integrability just quoted and
the definition of a push-forward; the edges have measure zero. The last
is GATE_6_BOUNDS section 5, steps A and B: $`f`$ is a superposition of
exponentials with coefficients decaying like $`e^{-(W-\delta')|\tau|}`$
(Lemma 3), the exchange of integrals is justified because
$`W-\delta'>\Phi`$, and each exponential gives the Mellin–Barnes
function. $`\blacksquare`$

$`T_\eta`$ is a two-dimensional measure and does not sit on
$`\gamma_0`$. On the real domain $`\arg z`$ is a multiple of $`\pi`$
(five values with spacelike diagonals, four with a timelike one; table
and figure in GATE_6_BOUNDS section 2), and the displacement moves it
away from those lines by little. The statement below is only that,
tested against holomorphic weights, the leading term of $`T_\eta`$ gives
the same numbers as four copies of the vertical segment.

## 4. The theorem

**Theorem G (the same functional).** Let the four cusps form a
light-like quadrilateral in any of the three kinematic regions, and let
$`f`$ satisfy the hypothesis of Lemma 3 with $`W>2\pi+0.8`$ (so that
$`W>\Phi`$ at every square). In units $`|t|=1`$, for fixed
$`\eta_0<\tfrac12-1/(2m)`$ and $`0<\eta\le\eta_0`$,

```math
\Big|\langle T_\eta,f\rangle-4\cdot\frac1{2\pi i}\int_\gamma f(L)\,dL\Big|\ \le\ C_F\,\eta\,\big(1+|\log|s/t||\big)
```

for every path $`\gamma`$ in $`S_W`$ between the lips, with $`C_F`$
depending on $`F`$ and $`\eta_0`$ only. Hence, on this class of
holomorphic weights,

```math
\lim_{\eta\to0}\langle T_\eta,f\rangle=4\,\Big\langle(\log z)_*\Big(C,\frac{\omega}{(2\pi i)^3}\Big),f\Big\rangle .
```

$`\eta^2st\,I_\eta[F]`$ is analytic near $`\eta=0`$ (Theorem M), so
$`I_\eta[F]`$ has a pole of order at most two, with coefficient
$`4M[F]/(st)`$.

*Proof.* By Lemma G3, $`\langle T_\eta,f\rangle=\eta^2st\,I_\eta[F]`$. By
GATE_6_BOUNDS Theorem U,
$`|\eta^2st\,I_\eta[F]-4M[F]|\le C_F\eta(1+|\log|s/t||)`$ at every
light-like square, in all three regions, under exactly these hypotheses.
By Lemma G2, $`M[F]=(2\pi i)^{-1}\int_\gamma f\,dL`$, and by Lemma G1 this
is the period of the geometric cycle. $`\blacksquare`$

This is Theorem U in other words. It holds on holomorphic test functions
only, and it is an equality of numbers produced by two functionals: the
kind of statement of which GATE_6_PROOF section 6 says that "a matching
scalar number in the absence of this boundary calculation does not close
the gate".

The benchmark weights $`\bar F^{(0)},\bar F^{(1)},\bar F^{(2)}`$ are in
the class (GATE_6_BOUNDS Lemma 3′ for $`\bar F^{(2)}`$, which is
holomorphic on a cover wider than $`\Phi`$), and so is the published
three-loop weight ([THREE_LOOP_WEIGHT.md](THREE_LOOP_WEIGHT.md)).

## 5. Five related requirements

Five things a global identification would need were put to this
project. The table says where each stands. The comparison chain of
GATE_6_PROOF section 6, item 2, is not among those settled.

| Requirement | Where |
| --- | --- |
| 1. The ambient complex space and the regulated polar divisor | Position space $`\mathbb C^D`$ minus the four cones $`x_{0i}^2=0`$, with the form $`\Omega_\eta`$ in $`D=4+2\eta`$ (GATE_6_CONTOUR sections 1, 11, 12 C and Appendix A.9 for non-integer $`D`$). $`\Sigma`$ meets the cones only on the four edges (Proposition 6, and Proposition 5 of GATE_6_BOUNDS), where the form is integrable because $`\eta>0`$. The common space of the two cycles is the strip $`S_W`$ with the lips marked |
| 2. Orientation and relative boundary of both cycles | $`\Sigma`$ has the orientation of $`\mathbb R^D`$ and the measure $`d^Dx_0/(-i\pi^{D/2})`$; its relative boundary is the four edges and infinity, both integrable for $`0<\eta<\tfrac12`$ (GATE_6_CONTOUR section 10). The geometric cycle pushes forward to $`\gamma_0`$ oriented from $`\ell_-`$ to $`\ell_+`$ (Lemma G1). The relative sign is fixed by the normalisation of the measure and by $`F=1`$ on both sides; the proof does not use the edge statement, which explains the circle (GATE_6_CLOSURE). No relative boundary data for a comparison chain is given |
| 3. Continuation through all collisions of moving poles | On $`\Sigma`$ zeros of the invariants from opposite sides of the path meet only on the edges, for every light-like square: this is the certificate, verified in interval arithmetic for every square, with constants scaled near the degenerate ones (GATE_6_CONTOUR sections 9 and 13, GATE_6_PHASE 7.1). No grouping of contours is needed in position space (section 7 below) |
| 4. No unaccounted residues | The Feynman integral equals the integral over $`\Sigma`$ by Stokes along $`x_0+i\lambda V`$, which crosses no cone (GATE_6_CONTOUR Lemmas 10(c), 11 and 15; CUSP_LOCAL_MODEL Theorem 13.3 for spacelike diagonals; Proposition 7 and Appendix A for the dimension). The parametric form is reached by a rotation that crosses none (Proposition 8). The Mellin lines are moved across no pole (GATE_6_BOUNDS step C). Independent of all of this, a numerical integral over $`\Sigma`$ itself gives the proved value to $`10^{-3}`$ in five runs with spacelike diagonals (GATE_6_CONTOUR section 12 D, with a paired comparison there for the displacement and its Jacobian), and an outside code gives the parametric side to $`10^{-10}`$ with spacelike diagonals and $`10^{-8}`$ in both timelike regions (GATE_6_BOUNDS section 5). A missed residue would be of order one |
| 5. The regulator limit and its compatibility with the period | For the functional: the limit exists, with the rate $`\eta(1+\vert\log\vert s/t\vert\vert)`$ uniform in the square (Theorem U), and $`I_\eta[F]`$ is meromorphic at $`\eta=0`$ (Theorem M) |

## 6. A heuristic for why the numbers agree

This section is a heuristic, not a statement about chains.

Freeze the far propagator at a cusp. The resulting cusp-local model has
the exact form (CUSP_LOCAL_MODEL section 8, the theorem "Lorentzian
derivation")

```math
\mathcal T^{\rm L}_\eta[F]=i\int_0^1d\beta\,\beta^{\eta-1}(1-\beta)^{\eta}\int_0^\infty\frac{dy\,y^{\eta-1}}{1+y}
\int_{-\pi}^{\pi}d\phi\,\big(1+e^{-i\phi}\big)^{\eta}\,f\big(i\phi-\log(1-\beta)-\log(1+y)\big).
```

This is a formula for the model. That the model equals a piece of the
integral over $`\Sigma`$ is not proved as a statement about chains
(CUSP_LOCAL_MODEL section 8); what is proved is that the full integral
is the sum of four such models up to a single pole (sections 9 to 12 and
14 there, and GATE_6_BOUNDS section 5 through the Mellin–Barnes form).

In the formula $`\beta`$ is the position along the light-like edge,
$`y`$ the collinear scale, and $`\phi`$ runs along a translate of
$`\gamma_0`$ by the real amount $`-\log(1-\beta)-\log(1+y)`$; the
translates join the two lip lines $`\operatorname{Im}L=\pm\pi`$, not the
points $`\ell_\pm`$. For $`g`$ continuous at $`(0,0)`$ with
$`|g|\le C(1-\beta)^{-a}(1+y)^{b}`$, $`a,b<1`$,

```math
\lim_{\eta\to0}\eta^2\int_0^1d\beta\,\beta^{\eta-1}\int_0^\infty\frac{dy\,y^{\eta-1}}{1+y}\,g(\beta,y)=g(0,0),
```

so the double pole keeps only $`\beta=y=0`$ and leaves
$`i\int f(i\phi)\,d\phi=2\pi i\,M[F]`$. Heuristically, $`\beta\to0`$
corresponds to the circle $`|a|=R`$ of the geometric cycle (an
interpretation, GATE_6_CLOSURE section 6); the collinear scale $`y`$
corresponds to the radius of the blow-up, whose residue is already taken
in $`\omega`$; and $`\theta`$ is the transverse angle on both sides. The
formula of CUSP_LOCAL_MODEL section 7 ("regulated circle") is a second
representation of the same model, as $`F`$ integrated over the circles
$`|z|=e^{\mp x}`$ with $`x`$ distributed with mean about $`\eta\pi^2/6`$.

Section 7 turns the correspondence for $`\beta`$ and $`y`$ into an exact
statement about chains, in the model.

## 7. A comparison chain in the cusp-local model

In the cusp-local model the Lorentzian chain can be compared with a
compact chain around the two divisors, exactly and at the level of
chains. This is the standard regularisation of a twisted cycle. It is
done here for the model only (the far propagator frozen), with spacelike
kinematics at the cusp. Code: `src/geocusp/twisted_cycle.py`.

**Setting** (CUSP_LOCAL_MODEL section 8, $`s=-1`$). With
$`x_0=x_2+\alpha p_1+\beta p_2+y_\perp`$ and $`\rho=|y_\perp|^2`$,

```math
w=x_{02}^2=-\alpha\beta-\rho,\qquad u_1=x_{01}^2=w-\beta,\qquad u_3=x_{03}^2=w+\alpha,\qquad z=-\frac{w}{u_1u_3},
```

and the regulated form is
$`\Omega_\eta=\rho^\eta f(\log z)\,d\alpha\wedge d\rho\wedge d\beta/(w\,u_1u_3)`$
on the complexified space of $`(\alpha,\beta,\rho)`$; the transverse angle
is a trivial circle. Its polar divisor is $`\{w\,u_1u_3=0\}`$, the three
cones, and it is multivalued around $`\rho=0`$.

**Lemma T1 (resolution).** The polynomial map

```math
\Psi(\beta,y,x)=(\alpha,\beta,\rho)=\big(y\,(x+\beta-\beta x),\ \beta,\ \beta(1-\beta)(1-x)\,y\big)
```

satisfies

```math
w=-\beta y,\qquad u_1=-\beta(1+y),\qquad u_3=(1-\beta)\,x\,y,\qquad z=-\frac{1}{(1-\beta)(1+y)\,x},
```

has Jacobian $`\partial(\alpha,\rho,\beta)/\partial(\beta,y,x)=-\beta(1-\beta)y`$, is invertible where
$`\beta(1-\beta)y\ne0`$ (with $`y=-w/\beta`$, $`x=u_3/((1-\beta)y)`$), and

```math
\Psi^*\Omega_\eta=-\,\beta^{\eta-1}(1-\beta)^{\eta}\;y^{\eta-1}(1+y)^{-1}\;(1-x)^{\eta}\,f(L)\;d\beta\wedge dy\wedge\frac{dx}{x},
\qquad L=\log\!\Big(\!-\frac1x\Big)-\log(1-\beta)-\log(1+y).
```

*Proof.* Substitution; `twisted_cycle.resolution_identities` checks every
identity in exact arithmetic. $`\blacksquare`$

The divisor $`y=0`$ is mapped to the line $`\alpha=\rho=0`$, the null
line through $`x_2`$ and $`x_3`$, and $`\beta=0`$ to the line
$`\beta=\rho=0`$, the null line through $`x_1`$ and $`x_2`$. So
$`(\beta,y,x)`$ is a chart of the blow-up of position space along the two
null lines through the cusp. The two exceptional divisors meet over the
cusp, the three cones and $`\rho=0`$ become the coordinate planes
$`\beta=0`$, $`y=0`$, $`x=0`$, $`x=1`$ (and $`\beta=1`$, $`y=-1`$), and the
form becomes a product. In the weighted chart of GATE_6_CLOSURE section
3, $`a\propto u_1`$ vanishes on $`\beta=0`$ and the radius of the blow-up
on $`y=0`$.

**The Lorentzian chain.** By the theorem "Lorentzian derivation" of
CUSP_LOCAL_MODEL section 8, the model integral, taken as an iterated
integral over the real domain with $`-i0`$, equals the integral of
$`\Psi^*\Omega_\eta`$ over

```math
Q=(0,1)_\beta\times(0,\infty)_y\times\ell ,
```

where $`\ell`$ is the unit circle of $`x`$ from $`x=1`$ clockwise back to
$`x=1`$ (with $`x=-e^{-i\phi}`$ this is the formula of section 6). The
steps from the real domain to $`Q`$ are identities between iterated
integrals: the $`\alpha`$ integral vanishes for $`\beta`$ outside
$`(0,1)`$, the $`\alpha`$ contour is closed around a cut, the $`\rho`$ ray
is rotated at fixed $`u_3/\rho`$, and the $`x`$ contour is moved at fixed
$`(\beta,y)`$, with two exchanges of order. The integral over the real
domain is not absolutely convergent, so this is not a homology: the
statement about chains starts at $`Q`$, which is why $`Q`$ is called the
reduced Lorentzian chain below. $`\ell`$ begins and ends on $`x=1`$, that
is on $`\rho=0`$, where the form vanishes.

**Lemma T2 (a segment and a circle).** Let $`0<R<1`$, $`\eta>0`$ not an
integer, and $`h`$ holomorphic on $`|\beta|\le R`$. Let $`S_R`$ be the
circle from $`\beta=R`$ counterclockwise back to $`R`$, with
$`\beta^{\eta-1}`$ continued along it, and $`D_R`$ the disc slit along
$`[0,R]`$ with the branch that is real on the upper lip. As chains
carrying a branch of $`\beta^\eta`$,

```math
\partial D_R=S_R-\big(e^{2\pi i\eta}-1\big)\,(0,R],\qquad\text{so}\qquad
\int_0^R\beta^{\eta-1}h\,d\beta=\frac1{e^{2\pi i\eta}-1}\oint_{S_R}\beta^{\eta-1}h\,d\beta .
```

*Proof.* The boundary of the slit disc is the circle, the lower lip from
$`R`$ to 0 with the branch $`e^{2\pi i\eta}\beta^\eta`$, and the upper lip
from 0 to $`R`$. The form $`\beta^{\eta-1}h\,d\beta`$ is closed on the
slit disc and integrable at 0 because $`\eta>0`$, so its integral over
the boundary vanishes. $`\blacksquare`$

**Theorem T.** Let $`0<\eta<1`$, $`0<R<1`$, and let $`f`$ be holomorphic
on $`|\operatorname{Im}L|<\pi+2\arcsin R+\delta`$ with
$`|f(L)|\le Ae^{\sigma|\operatorname{Re}L|}`$, $`\sigma<1-\eta`$
(polynomial growth and $`z^p`$ with $`|\operatorname{Re}p|<1-\eta`$
included). Write $`\tau_\beta=(R,1)`$, $`\tau_y=(R,\infty)`$ and
$`A_\beta=(e^{2\pi i\eta}-1)^{-1}S_R+\tau_\beta`$, likewise $`A_y`$. Then

```math
Q=A_\beta\times A_y\times\ell+\partial K,\qquad
K=\frac{-D_R\times A_y\times\ell+(0,1)\times D_R\times\ell}{e^{2\pi i\eta}-1},
```

as chains carrying the branches of $`\beta^\eta y^\eta(1-x)^\eta`$ and of
$`f`$, and therefore

```math
\int_Q\Psi^*\Omega_\eta=\frac{P_\eta}{(e^{2\pi i\eta}-1)^2}+\frac{E^\beta_\eta+E^y_\eta}{e^{2\pi i\eta}-1}+G_\eta ,
```

If $`f`$ is also holomorphic on $`-2\pi-\delta<\operatorname{Im}L<\pi+\delta`$,
as the cited theorem requires, the left side is
$`\mathcal T^{\rm L}_\eta[F]`$. Here

$`P_\eta`$ is the integral of $`\Psi^*\Omega_\eta`$ over the compact
chain $`S_R\times S_R\times\ell`$, $`E^\beta_\eta`$ over
$`S_R\times\tau_y\times\ell`$, $`E^y_\eta`$ over
$`\tau_\beta\times S_R\times\ell`$ and $`G_\eta`$ over
$`\tau_\beta\times\tau_y\times\ell`$. All four are analytic for
$`|\operatorname{Re}\eta|<1-\sigma`$, and

```math
P_0=(2\pi i)^3\,M[F]=\int_CF\,\omega ,
```

the period of the weighted-divisor form over the capped cycle.

*Proof.* Write $`c=(e^{2\pi i\eta}-1)^{-1}`$. By Lemma T2,
$`(0,R]=c\,(S_R-\partial D_R)`$, so $`(0,1)=A_\beta-c\,\partial D_R`$, and
the same in $`y`$. Hence

```math
Q=(0,1)\times(A_y-c\,\partial D_R)\times\ell
=A_\beta\times A_y\times\ell-c\,\partial D_R\times A_y\times\ell-c\,(0,1)\times\partial D_R\times\ell .
```

Chains are locally finite in the complement of the six planes. The
chains $`(0,1)`$, $`A_y`$ and $`\ell`$ have no boundary there: their ends
are at the punctures $`\beta=0`$, $`y=0`$, at $`\beta\to1`$ and
$`y\to\infty`$, or at the zero $`x=1`$ of the form, and
$`\partial A_y=0`$ at $`y=R`$ because
$`\partial S_R=(e^{2\pi i\eta}-1)[R]`$. (Truncating $`K`$: the faces at
$`\beta\to1`$, $`y\to\infty`$ and $`x\to1`$ have one coordinate constant,
so the 3-form restricts to zero on them, and the faces $`|\beta|=\varepsilon`$,
$`|y|=\varepsilon`$ contribute $`O(\varepsilon^\eta)`$.) With
$`\partial(a\times b)=\partial a\times b+(-1)^{\dim a}a\times\partial b`$,
$`\partial(D_R\times A_y\times\ell)=\partial D_R\times A_y\times\ell`$ and
$`\partial((0,1)\times D_R\times\ell)=-(0,1)\times\partial D_R\times\ell`$,
which gives the first identity. The coefficient of the form is $`\beta^{\eta-1}y^{\eta-1}`$
times a function holomorphic for $`|\beta|,|y|\le R`$ (the argument of
$`f`$ moves by at most $`2\arcsin R`$ in imaginary part), so the form is
closed on $`K`$ and integrable at the slits, and its integral over
$`\partial K`$ vanishes. Expanding $`A_\beta\times A_y`$ gives the four
terms. Each is an integral of a function analytic in $`\eta`$ over a
chain on which every factor is integrable, with ends at $`\beta\to1`$ and
$`y\to\infty`$ that converge uniformly for $`\eta`$ near 0. At
$`\eta=0`$ the torus integral is two residues,
$`P_0=(2\pi i)^2\cdot i\int_{-\pi}^{\pi}f(i\phi)\,d\phi=(2\pi i)^3M[F]`$, and
$`\int_CF\omega=(2\pi i)^3M[F]`$ by Lemma G1. $`\blacksquare`$

**What it says.** In the model the reduced Lorentzian chain $`Q`$ is
homologous, by the explicit chain $`K`$, to its regularisation
$`A_\beta\times A_y\times\ell`$. The leading part of the regularisation
is the compact chain $`S_R\times S_R\times\ell`$: a circle around the
exceptional divisor $`\beta=0`$, a circle around the exceptional divisor
$`y=0`$, and the loop between the lips, with coefficient
$`(e^{2\pi i\eta}-1)^{-2}=(2\pi i\eta)^{-2}(1+O(\eta))`$. At $`\eta=0`$ its
period is that of the capped cycle, $`P_0=\int_CF\omega`$; this equates
two numbers, with the constant of the measure and the transverse circle
dropped from $`\Omega_\eta`$. The remaining three chains have one circle
or none and contribute at most a single pole. So

```math
\int_Q\Psi^*\Omega_\eta=\frac{1}{(2\pi i\,\eta)^2}\int_CF\,\omega+O\Big(\frac1\eta\Big).
```

This has the shape asked for in GATE_6_PROOF section 6, item 2, in the
model: $`Q`$ minus $`(e^{2\pi i\eta}-1)^{-2}`$ times the compact chain is
$`\partial K`$ plus three explicit locally finite chains whose periods
are analytic at $`\eta=0`$. They are not relative faces, and the compact
chain is not identified with the tube over $`C`$. For the segment
$`0<\beta<R`$ next to the cusp, Lemma T2 makes exact what GATE_6_CLOSURE
calls an interpretation.

**The twisted cycle of the model is unique.** For $`F=z^p`$ the form
$`\Psi^*\Omega_\eta`$ is a product of powers of the six linear functions
$`\beta`$, $`1-\beta`$, $`y`$, $`1+y`$, $`x`$, $`1-x`$. The complement of
the six planes has Poincaré polynomial $`(1+2t)^3`$, and its cohomology
with coefficients in the local system of the form is one-dimensional, in
degree 3 (computed with Sage from the Aomoto complex of the
Orlik–Solomon algebra at $`\eta=3/10`$, $`p=1/5`$, where the exponents
are non-resonant: `external/sage/twisted_cohomology.py`; by Künneth the
same holds for every $`\eta\notin\mathbb Z`$). So up to a factor there is
one locally finite twisted cycle in the resolved model, and it comes from
a compact one when $`\eta`$, $`p`$, $`\eta-p`$ and $`2\eta-p`$ are not
integers. The regularised chain $`A_\beta\times A_y\times\ell`$ is it.
The torus $`S_R\times S_R\times\ell`$ alone is not a twisted cycle for
$`\eta\ne0`$, so this uniqueness says nothing about $`C`$.

**Numerical checks** (`tests/test_twisted_cycle.py`). For $`z^{0.2}`$,
$`z^{-0.3}`$ and $`z^0`$ at $`\eta`$ from 0.3 to 0.001 the integral over
$`Q`$ agrees with the closed form of CUSP_LOCAL_MODEL section 8 to
$`10^{-13}`$, and with the sum of the four terms to $`10^{-12}`$. With
$`f=1/(L-3.9i)`$, whose pole lies inside the strip needed for $`R=0.5`$
and outside the one for $`R=0.3`$, the identity holds at $`R=0.3`$ and
fails by 2 per cent at $`R=0.5`$: the width in the hypothesis is needed.
A review recomputed the four terms for $`z^{0.2}`$ in 25-digit
arithmetic and the Aomoto complex with its own code. For
$`\log^2z+\pi^2`$, which does not factorise, the part of $`Q`$ over
$`(0,R)^2`$ equals the torus term to $`10^{-12}`$ of the total at
$`\eta=0.3,0.1,0.01,0.001`$ with $`R=0.5`$; $`P_\eta/(2\pi i)^3`$ is
$`6.474+0.41i`$ at $`\eta=0.01`$ and $`6.570+0.04i`$ at $`0.001`$,
tending to $`M[F]=6.5797`$; and $`\eta^2\mathcal T^{\rm L}_\eta/2\pi i`$ is
6.651 and 6.587.

**Proposition T′ (the full integrand next to the cusp).** Keep the far
propagator and the exact cross-ratio (CUSP_LOCAL_MODEL section 9, $`s=-1`$,
$`t=-T<0`$):

```math
x_{04}^2=-T(1-\beta)-\alpha\,(T+\beta)-\rho+c\,\kappa,\qquad c=2\sqrt{T(1+T)},\qquad z=\frac{w\,x_{04}^2}{u_1u_3\,T},
```

where $`\kappa=\sqrt\rho\cos\vartheta`$ is the component of $`y_\perp`$ along
the transverse part of the far edge and $`\vartheta`$ has the density
proportional to $`\sin^{2\eta}\vartheta`$ on $`(0,\pi)`$ (the transverse
space has $`2+2\eta`$ dimensions). Put

```math
r=\frac{x_{04}^2}{t}=1-\beta+\alpha\Big(1+\frac\beta T\Big)+\frac\rho T-\frac cT\sqrt\rho\,\cos\vartheta ,
```

and let $`\delta(R)`$ be the bound
$`R+R(1+2R)(1+R/T)+2R^2(1+R)/T+(c/T)R\sqrt{2(1+R)}`$ for $`|r-1|`$ on
$`|\beta|,|y|\le R`$, $`|x|=1`$. Suppose $`\delta(R)<1`$ and $`f`$ is
holomorphic on
$`|\operatorname{Im}L|<\pi+2\arcsin R+\arcsin\delta(R)+\delta_0`$, with the
growth of Theorem T. Then $`t`$ times the full regulated form, integrated
over $`\vartheta`$, pulls back under $`\Psi`$ to the form of Lemma T1 with
$`f(L)`$ replaced by

```math
\tilde f(L;\beta,y,x)=\Big\langle\frac{f(L+\log r)}{r}\Big\rangle_\vartheta ,
```

which is holomorphic in $`(\beta,y)`$ for $`|\beta|,|y|\le R`$ and equals
$`f(L)`$ at $`\beta=y=0`$. Hence the integral over $`(0,R]^2\times\ell`$
equals $`(e^{2\pi i\eta}-1)^{-2}`$ times the integral over
$`S_R\times S_R\times\ell`$, and the period of that torus at $`\eta=0`$ is
again $`(2\pi i)^3M[F]`$.

*Proof.* $`r`$ is a polynomial in $`\beta,y,x`$ and $`\sqrt\rho\cos\vartheta`$,
equal to 1 at the corner, with $`|r-1|\le\delta(R)<1`$ on the region, so
$`1/r`$ and $`f(L+\log r)`$ are holomorphic in those four quantities. The
density of $`\vartheta`$ is symmetric under $`\vartheta\to\pi-\vartheta`$,
so only even powers of $`\sqrt\rho\cos\vartheta`$ survive the average, and
they are polynomials in $`\rho=\beta(1-\beta)(1-x)y`$. So $`\tilde f`$ is
holomorphic in $`(\beta,y)`$ on the bidisc, and Lemma T2 applies in
$`\beta`$ and in $`y`$ as in Theorem T. At the corner $`r=1`$.
$`\blacksquare`$

Numerically (`twisted_cycle.full_near_end`): at $`T=1.7`$, $`\eta=0.3`$,
$`R=0.05`$ and at $`T=0.6`$, $`\eta=0.1`$, $`R=0.03`$, for the weights 1,
$`\log^2z+\pi^2`$ and $`z^{0.2}`$, the square and the torus term agree to
$`3\times10^{-15}`$, while their common value differs from that of the
model by about one per cent (for example $`83.644i`$ against $`82.736i`$).

So next to each cusp the leading compact chain and its period are the
same for the full integrand as for the model. This is a local
statement about the reduced form. It does not say how the contour is
brought to that form.

**Proposition T″ (the far end of an edge piece).** Keep the full
integrand. Let $`0<\eta<\tfrac12`$ and let $`f`$ be holomorphic on
$`|\operatorname{Im}L|<\pi+\delta_1`$ with the growth of Theorem T; the
radii $`R_b`$ and $`R_Y`$ below are small, depending on $`\delta_1`$ and
$`T`$. At the far end $`\beta\to1`$ of the edge piece of the edge
$`(2,3)`$ put $`b=1-\beta`$, the dilation about the next cusp $`x_3`$.
There are two corners.

*Corner 1, the edge $`(2,3)`$.* In the coordinates of Lemma T1 put
$`y=bY`$. Then $`x_{04}^2=-bT\,N`$ with

```math
N=1+\Big(1+\frac1T\Big)A-\frac cT\sqrt P\cos\vartheta+\frac{b\,(P-A)}{T},\qquad A=Y\,(1-b(1-x)),\quad P=(1-b)(1-x)\,Y,
```

and $`t`$ times the full form is

```math
-\,b^{2\eta-1}(1-b)^{\eta-1}\;Y^{\eta-1}(1+bY)^{-1}\;(1-x)^\eta\,\frac{f(L)}{N}\;db\wedge dY\wedge\frac{dx}{x},
\qquad L=\log\!\Big(\!-\frac{N}{(1+bY)\,x}\Big).
```

*Corner 2, the edge $`(3,4)`$*, the null line on which $`x_{03}^2`$ and
$`x_{04}^2`$ vanish together. (The edge runs from $`x_3`$ at $`\beta=1`$
to $`x_4`$ at $`\beta=-T`$, so $`b>0`$ is on the edge itself: at $`Y=0`$
the point is $`x_3+\tfrac{b}{T+1}\,p_3`$.) Let
$`v`$ be the transverse position, $`e`$ the unit transverse direction of
the far edge, $`v_*=b\sqrt{T/(T+1)}\,e`$, and $`\alpha_4`$ the zero of
$`x_{04}^2`$ in $`\alpha`$. Put

```math
\alpha=\alpha_4+b\,Y,\qquad |v-v_*|^2=b^2\,\frac{(T+1-b)(1-x)\,Y}{T+1}.
```

Then, exactly, $`x_{03}^2=b^2xY`$, $`x_{04}^2=-(T+1-b)\,bY`$ and
$`x_{02}^2=-bW`$ with $`W=T/(T+1)`$ at $`Y=0`$, and $`t`$ times the full
form is

```math
-\,b^{2\eta-1}\Big[\frac{(T+1-b)(1-x)}{T+1}\Big]^{\eta}\,Y^{\eta-1}\;\frac{-T}{(T+1)\,W\,x_{01}^2}\;f(L)\;db\wedge dY\wedge\frac{dx}{x},
\qquad L=\log\!\Big(\!-\frac1x\Big)+\log\frac{-W\,(T+1-b)}{x_{01}^2\,T},
```

where $`-T/((T+1)Wx_{01}^2)`$ and the last logarithm's argument equal 1
at the corner. Here the square root is $`\sqrt{P_2}`$ with
$`P_2=(T+1-b)(1-x)Y/(T+1)`$, the angle $`\vartheta'`$ is that of
$`v-v_*`$ against $`e`$, and $`W`$ and $`x_{01}^2`$ are polynomials in
$`b`$, $`Y`$, $`x`$ and $`\sqrt{P_2}\cos\vartheta'`$ divided by
$`T+1-b`$; at $`Y=0`$ they are $`T/(T+1)`$ and $`-(1-b/(T+1))`$.

Both displayed forms are the integrands for $`b`$ increasing. As
pull-backs of the form they have the opposite sign, since
$`d\beta=-db`$.

In both corners the factors other than the powers of $`b`$ and $`Y`$
depend on the transverse direction through one square root times a
cosine, and after the transverse integral they are holomorphic in
$`(b,Y)`$ near $`(0,0)`$, as in Proposition T′. Hence, for $`R_b`$ and
$`R_Y`$ small,

```math
\int_{(0,R_b]\times(0,R_Y]\times\ell}=\frac{1}{(e^{4\pi i\eta}-1)(e^{2\pi i\eta}-1)}\int_{S_{R_b}\times S_{R_Y}\times\ell},
```

and the period of each torus at $`\eta=0`$ is $`(2\pi i)^3M[F]`$.

*Proof.* The identities for the invariants are substitutions
(`tests/test_twisted_cycle.py` checks those of corner 2 to
$`10^{-14}`$ at complex points). Lemma T2 applies with the exponent $`2\eta`$ in $`b`$ and
$`\eta`$ in $`Y`$. $`\blacksquare`$

Numerically (`twisted_cycle.far_end_corner`, $`T=1.7`$, $`\eta=0.3`$,
$`R_b=0.1`$, $`R_Y=0.02`$): for the weights 1, $`\log^2z+\pi^2`$ and
$`z^{0.2}`$ the rectangle and the torus term agree to $`5\times10^{-15}`$
at both corners, and for $`\log^2z+\pi^2`$ the torus periods divided by
$`(2\pi i)^3`$ are $`6.528+0.06i`$ and $`6.527+0.06i`$ at $`\eta=0.001`$,
against $`M[F]=6.580`$.

So an edge piece has three corners. Their compact chains carry the
coefficients $`(e^{2\pi i\eta}-1)^{-2}`$ at the near end and
$`[(e^{4\pi i\eta}-1)(e^{2\pi i\eta}-1)]^{-1}`$ at each of the two far
corners, that is $`1,\tfrac12,\tfrac12`$ times $`(2\pi i\eta)^{-2}`$ to
leading order, each with the period $`(2\pi i)^3M[F]`$: two units for an
edge piece, four for the two edge pieces of the square. The sum equals
the proved $`4M[F]`$. That nothing else contributes a double pole is the
edge-piece theorem (Proposition A′ below); it does not follow from the
local identities.

**Proposition T‴ (the compact chain at the near end is a tube over the
geometric cycle).** In the weighted chart of GATE_6_CLOSURE section 3,
with the twistors of `real_square_twistors`,

```math
a=\sqrt{t/s}\;\frac{x_{01}^2}{x_{04}^2},\qquad d=-\sqrt{t/s}\;\frac{x_{03}^2}{x_{04}^2},\qquad ad-bc=\frac{x_{02}^2}{x_{04}^2},
```

exactly, up to the signs of the last two, which depend on the
normalisation of the spinors (as displayed at the angle 1.1 of
`real_square_twistors`, both reversed at 2.3). The three ratios are
constant to $`10^{-13}`$ on 120 real points, the first constant squared
is $`t/s`$, and $`bc/(ad)=1+z`$ to $`10^{-11}`$. With the full $`x_{04}^2`$,
on the divisor $`y=0`$ of the resolved coordinates

```math
a=\frac{1}{\sqrt{t/s}}\,\frac{\beta}{1-\beta},\qquad z=-\frac1x ,
```

so $`y=0`$ is the exceptional divisor $`E`$ with the coordinates
$`(a,z)`$ of GATE_6_CLOSURE, and the cap $`z=-1`$ is $`x=1`$, that is
$`\rho=0`$. The capped cycle $`C=\{|a|=R_a\}\times\{z=e^{i\phi}\}`$ (times
the transverse circle) is therefore a circle around $`\beta=0`$ times the
loop $`\ell`$, on $`y=0`$. The circle $`|a|=R_a`$ is
$`|\beta/(1-\beta)|=k`$ with $`k=R_a\sqrt{t/s}`$; it meets the segment at
$`\beta=k/(1+k)`$ and lies in $`|\beta|\le k/(1-k)`$, so
$`k/(1-k)\le R`$ is needed. Lemma T2 holds for any closed curve around
the puncture based at a point of the segment, so in Proposition T′ the
circle $`|\beta|=R`$ can be replaced by that one, with the segment
$`(0,k/(1+k)]`$, and the compact chain is then the set of points with
$`|y|=R`$ over $`C`$: a tube around $`E`$ over the geometric cycle. At
$`\eta=0`$ the reduced form has the residue
$`\pm F\,\frac{da}{a}\wedge\frac{dz}{z}`$ on $`y=0`$, whose period over
the circle and the loop is $`(2\pi i)^2M[F]`$; the tube gives $`2\pi i`$
times that, which is $`P_0`$. (The overall sign of the comparison with
example 36's cycle is settled after Proposition T⁗, in "The sign relative
to example 36".) The integral of $`\omega`$ over the fibre
angle is $`2\pi i\,\frac{da}{a}\wedge\frac{dz}{z}`$ (Lemma G1), so this
is $`\int_CF\omega`$.

*Proof.* The three ratios are the standard relation between brackets
and invariants, with constants fixed by the normalisation; on $`y=0`$,
$`\alpha=\rho=0`$, so $`x_{01}^2=s\beta`$, $`x_{04}^2=t(1-\beta)`$ and
$`z=-1/x`$ by Lemma T1 and the formula for $`x_{04}^2`$.
`twisted_cycle.chart_dictionary` evaluates the chart on the complexified
points of the tube: the two relations hold up to $`1.6\times10^{-2}`$,
$`1.6\times10^{-3}`$, $`1.5\times10^{-4}`$ at $`|y|=10^{-4},10^{-6},10^{-8}`$,
that is up to $`O(\sqrt{|y|})`$. $`\blacksquare`$

The transverse circle of $`C`$ is the phase of $`b`$, which is the
transverse angle on $`E`$ only in the sense of GATE_6_CLOSURE section 3
(a numerical statement at leading order). In the propositions above the
transverse angle is integrated. On the tube $`|d|/|y|\to\sqrt{s/t}`$, so
$`y`$ is proportional to the square of the radial variable $`\lambda`$
of the weights $`(1,1,2)`$: one turn of $`y`$ with the full transverse
circle is one turn of $`\lambda`$ with the fibre angle in $`[0,\pi)`$,
the range in Lemma G1.

**Proposition T⁗ (the compact chains at the far end are tubes over the
geometric cycle).** Take the two corners of Proposition T″ at the far end
$`\beta\to1`$ (the cusp $`x_3`$), with $`T=t/s`$ and $`|s|=1`$. Use the
weighted chart of GATE_6_CLOSURE section 3 at $`x_3`$:
- for corner 2 (the edge $`(3,4)`$), the chart of the twistors
  $`(Z_2,Z_3,Z_4,Z_1)`$;
- for corner 1 (the edge $`(2,3)`$), that of $`(Z_3,Z_2,Z_1,Z_4)`$.

In each chart the strict line is that edge, and $`a=0`$ is $`x_3`$. To
leading order in $`b`$ and $`Y`$:

| | $`a`$ | $`d`$ | $`z`$ |
| --- | --- | --- | --- |
| corner 2 | $`\sqrt{s/t}\,\frac{T}{T+1}\,b`$ | $`\sqrt{t/s}\,\frac{T+1}{T}\,bY`$ | $`-x`$ |
| corner 1 | $`\sqrt{t/s}\;b`$ | $`\sqrt{s/t}\;bY`$ | $`-x`$ |

So, for small radii, each corner torus
$`\{|b|=R_b\}\times\{|Y|=R_Y\}\times\ell`$ is a tube over the geometric
cycle. It lies on the exceptional divisor of the weighted blow-up along its
own edge at $`x_3`$, with the loop of $`z`$ traversed as $`z=-x`$; at the
near end it was $`z=-1/x`$. The argument of Proposition T‴ then applies
unchanged: Lemma T2 holds for any closed curve around the puncture.

*Proof.* The identities behind Proposition T‴ are identities between
brackets, so they hold for every labelling of the square.
- In the chart of $`(Z_2,Z_3,Z_4,Z_1)`$, the products
  $`a\,x_{01}^2/x_{02}^2`$, $`d\,x_{01}^2/x_{04}^2`$ and
  $`(ad-bc)\,x_{01}^2/x_{03}^2`$ are constants.
- In the chart of $`(Z_3,Z_2,Z_1,Z_4)`$, so are $`a\,x_{01}^2/x_{04}^2`$,
  $`d\,x_{01}^2/x_{02}^2`$ and $`(ad-bc)\,x_{01}^2/x_{03}^2`$.

On the corners the invariants are exact:
- corner 2 (Proposition T″): $`x_{03}^2=b^2xY`$,
  $`x_{04}^2=-(T+1-b)\,bY`$, $`x_{02}^2=-bW`$, with $`W\to T/(T+1)`$;
- corner 1, from $`\alpha=bA`$, $`\rho=b^2P`$:
  $`x_{02}^2=-b(1-b)Y`$, $`x_{03}^2=b^2xY`$,
  $`x_{01}^2=-(1-b)(1+bY)`$, $`x_{04}^2=-bTN`$, with $`N\to1`$.

So $`a\propto b`$, $`d\propto bY`$ and $`ad-bc\propto b^2xY`$. Hence
$`z=-(ad-bc)/(ad)\propto x`$. In both charts at $`x_3`$ the first chart
constant squared is $`s/t`$: $`a=\sqrt{s/t}\,x_{02}^2/x_{01}^2`$,
respectively $`\sqrt{s/t}\,x_{04}^2/x_{01}^2`$, up to sign. With
$`x_{02}^2/x_{01}^2\to bT/(T+1)`$ and $`x_{04}^2/x_{01}^2\to bT`$ this gives
the column $`a`$ of the table. At the near end it is $`t/s`$. The corrections are $`O(b)`$ and $`O(\sqrt Y)`$, the latter
through $`W`$ and $`N`$, which contain $`\sqrt P`$. $`\blacksquare`$

*Numerically* (`far_end_chart_dictionary`; 40 points of each torus, the
point built in Minkowski space and its chart solved from the twistors):

| $`\vert b\vert=\vert Y\vert`$ | $`\vert a/(bk_a)-1\vert`$ | $`\vert z/x+1\vert`$ | $`\vert d/(bYk_d)-1\vert`$ |
| --- | --- | --- | --- |
| $`10^{-4}`$ | $`3.2\times10^{-2}`$ | $`3.3\times10^{-2}`$ | $`2.3\times10^{-6}`$ |
| $`10^{-6}`$ | $`3.3\times10^{-3}`$ | $`3.6\times10^{-3}`$ | $`2.0\times10^{-4}`$ (round-off) |
| $`10^{-8}`$ | $`3.3\times10^{-4}`$ | (float64 noise) | (float64 noise) |

The rows are the larger of the two corners. The criterion set before the
run asked for the spread to fall at least linearly with the size. It falls
like the square root, which is the $`O(\sqrt Y)`$ correction of the proof.
The $`d`$ entry is already round-off at $`10^{-6}`$
($`\varepsilon/|bY|\approx2\times10^{-4}`$); at $`10^{-8}`$, $`d`$ is of size
$`bY=10^{-16}`$, below what double precision resolves. The $`d`$ column
falls like $`|bY|`$ at corner 1 and like $`|b|\sqrt{|Y|}`$ at corner 2
before round-off.

So the four units of the double pole are carried by:
- at the near-end cusps, one tube over the geometric cycle each, with the
  factor $`(e^{2\pi i\eta}-1)^{-2}`$;
- at the far-end cusps, two tubes each, one on each edge's divisor, with the
  factor $`\big((e^{4\pi i\eta}-1)(e^{2\pi i\eta}-1)\big)^{-1}`$, which is
  half the near-end factor at $`\eta\to0`$.

The periods confirm this: each torus has period $`(2\pi i)^3M[F]`$, by
Propositions T′ and T″.

*Orientation* (`torus_degrees`). Let $`\varphi`$ be the closed form
$`(2\pi i)^{-3}\,d\log a\wedge d\log z\wedge d\log d`$ on the complement of
$`\{a=0\}`$, $`\{d=0\}`$, $`\{z=0\}`$ and $`\{z=\infty\}`$. Its integral over
a compact torus is the degree of that torus onto the tube over the
geometric cycle in its chart.

- *Set-up.* The transverse direction is taken orthogonal to the far edge.
  There the invariants depend on $`\rho`$ only, and the maps are
  single-valued; $`a`$, $`z`$, $`d`$ are the exact invariant ratios above.
- *Degrees* (trapezoid rule, stable under refinement), of the tori with
  $`b`$, $`\beta`$, $`y`$, $`Y`$ counterclockwise and $`x`$ clockwise: $`-1`$
  at the near end, $`+1`$ at both far corners. As parts of the regularised
  Lorentzian chain, oriented by $`\beta`$ increasing, the far tori enter
  with $`b`$ clockwise (Lemma T2 applied to $`-(0,R_b]`$). So all three have
  degree $`-1`$. So each torus covers the $`(a,z,d)`$ torus once; the single
  covering in the fibre angle rests on the statement after Proposition T‴.
- *Residue signs.* The pull-back of $`t\Omega_0`$ is
  $`-F\,d\log a\wedge d\log z\wedge d\log d`$ at all three ends: exactly in
  the slice $`\kappa=0`$, checked to 28–32 digits. Proposition T″'s
  displayed integrands, for $`b`$ increasing, are minus the pull-backs.
- *Product.* $`(-1)(-1)=+1`$ at every end. Each degree on its own depends
  on the chart. The two charts at $`x_3`$ differ by
  $`(a,b,c,d)\to(d,c,b,a)`$, which reverses
  $`d\log a\wedge d\log z\wedge d\log d`$. Only the product is
  chart-independent.
- *What this establishes.* Each compact torus has $`|\text{degree}|=1`$
  onto the $`(a,z,d)`$ torus. The four cusp units carry the same sign of
  period. The orientation "of example 36" is here *defined* through the
  period: the one whose period is $`+(2\pi i)^3M[F]`$, with the
  normalisation fixed by $`F=1`$ (section 4). The sign relative to
  example 36's own form $`da\,db\,dc\,dd/(a\,d\,(ad-bc))`$, with its
  radial-last convention, is settled in the next paragraph.

A first set-up of this check was ill-posed and is recorded. It fixed a
transverse angle at which the far propagator depends on $`\sqrt\rho`$.
That root changes sign around the loops, so the 3-torus was not closed, and
the integrals did not converge to integers.

The degrees are computed in the slice orthogonal to the far edge. This is
the degree of the leading-order map, which does not depend on the
transverse angle; at leading order the reduced form is $`F`$ times the
form in the slice $`\kappa=0`$. (An earlier version of this paragraph
gave the signs in the chart's own convention, $`+1`$ at the far end; an
internal review corrected that.)

**The sign relative to example 36.** Write
$`w=da\,db\,dc\,dd/(a\,d\,(ad-bc))`$ in the chart $`(Z_1,Z_2,Z_3,Z_4)`$ and
$`U=\{a\ne0,\ d\ne0,\ bc\ne ad\}`$, the complement of the four cones
$`x_{0i}^2=0`$ in the chart.

- *Topology.* $`(a,d,b,c)\mapsto(a,d,b,c/(ad))`$ identifies $`U`$ with
  $`(\mathbb C^*)^2\times(\mathbb C^2\setminus\{bc'=1\})`$. The second factor
  has Poincaré polynomial $`1+t+t^2`$ (Gysin), so $`H_4(U;\mathbb Z)=\mathbb Z`$
  (Künneth). The tube over example 36's cycle has $`w`$-period
  $`(2\pi i)^4\ne0`$, so $`w`$ detects $`H_4(U;\mathbb Z)`$: two 4-cycles in
  $`U`$ with equal $`w`$-periods are homologous.
- *The near-end compact chain* is $`\operatorname{sign}(-J_0)`$ times the
  torus of Lemma T1 ($`\beta`$, $`y`$ counterclockwise, $`x`$ clockwise, in
  that order) times the real transverse circle (last), with
  $`J_0=\det[p_1,p_2,e_1,e_2]`$. The sign is that of
  $`\det\partial x_0/\partial(\alpha,\rho,\beta,\theta)=-J_0/2`$: the standard
  orientation of $`\mathbb R^4`$ against the order $`(\alpha,\rho,\beta)`$ in
  which $`\Omega_\eta`$ is written and the model integral is a positive
  measure (CUSP_LOCAL_MODEL section 8).
- *Result.* Its $`w`$-period is $`+(2\pi i)^4`$
  (`twisted_cycle.example36_orientation`: $`1.0000000000`$, stable in the
  number of points). So in $`H_4(U;\mathbb Z)`$ the near-end compact chain
  is $`+1`$ times the tube over example 36's capped cycle, with its
  orientation $`(\arg a,\arg z,\theta,\arg r)`$.
- *Independently* (an internal review, without the chain conventions above):
  $`w=-4i\,x_{13}^2x_{24}^2\,d^4x_0/\prod_ix_{0i}^2`$ in every cyclic and
  reflected labelling, in twelve settings; with the transverse circle
  oriented so that $`(\alpha,\rho,\beta,\theta)`$ is the standard orientation,
  $`\oint_\theta w=2\pi i\,\Omega_0`$ ($`|s|=1`$, far propagator frozen); and
  each cusp contributes $`+M[F]/\eta^2`$. Together these give the same
  sign. The review also checked the far corners directly in four
  dimensions, at $`x_3`$ and at $`x_1`$, and the near end at $`x_4`$: all
  $`+1`$. (Those are the ends of the image under $`i\to i+2`$; the edge
  piece $`-T<\beta<0`$ has its near end at $`x_1`$ and its far end at
  $`x_4`$, Lemma O. The sign result stands, since $`U`$ does not
  distinguish the cusps.)
- *Scope.*
  - This is a statement about classes in $`H_4(U;\mathbb Z)`$, at
    $`\eta=0`$, for single-valued $`F`$. It is not a chain identity.
  - For weights with branches, $`H_4(U;\mathbb Z)`$ does not apply
    directly. The next paragraph covers them, at $`\eta=0`$ and the near
    end, on the cover where $`\log z`$ is single-valued.
  - $`U`$ does not distinguish the cusps: all four tubes are one class
    there. Which cusp a unit belongs to still rests on Propositions T‴
    and T⁗.
  - The near-end chain is the leading compact chain of the regularised
    reduced chain. The step from the real chain to it is one chain (Lemma S),
    absolutely integrable (Lemma S′).
  - The function checks the near end only for $`s<0`$ at $`x_2`$ and
    refuses a torus too large to be in $`U`$ (at radius $`0.5`$ the period
    is not an integer).

**Weights with branches** (`twisted_cycle.near_end_lifted_periods` and
`far_end_lifted_periods`; at $`\eta=0`$).

- *The cover.* In $`U\cong(\mathbb C^*)^2_{a,d}\times X`$, with
  $`X=\mathbb C^2\setminus\{bc'=1\}`$ and $`z=bc'-1`$, take the cover
  $`\tilde X=\{(b,c',L):e^L=bc'-1\}`$ on which $`L=\log z`$ is single-valued.
  Restrict it to $`\tilde X_N=L^{-1}(N)`$, with $`N`$ a contractible
  neighbourhood of the segment $`\{\operatorname{Re}L=0,\ |\operatorname{Im}L|\le\pi\}`$
  (for example $`|\operatorname{Re}L|<0.3`$, $`|\operatorname{Im}L|<\pi+0.05`$).
- *Topology.* $`L:\tilde X_N\to N`$ is a Lefschetz fibration with fibre
  $`\mathbb C^*`$. Its two critical values $`\pm i\pi`$ (where $`z=-1`$)
  both have the fibre circle as vanishing cycle. So
  $`\tilde X_N\simeq S^2`$, and
  $`H_4\big((\mathbb C^*)^2\times\tilde X_N;\mathbb Z\big)\cong\mathbb Z`$.
  The generator is the lift of example 36's tube: its capped cycle lifts
  to a 2-sphere, with the fibre circle collapsing at both ends
  $`L=\pm i\pi`$.
- *The near-end chain lifts to a closed chain.* Continue $`L`$ along it,
  $`L=i\xi+\operatorname{Log}(z\,e^{-i\xi})`$ with $`x=-e^{-i\xi}`$ and
  $`\xi\in(-\pi,\pi)`$.
  - The two ends of the $`x`$-loop sit at $`x=1`$, where $`\rho=0`$ and
    the transverse circle collapses. So they leave no boundary.
  - Its values of $`L`$ stay in $`N`$: on the sampled points at
    $`R=0.02`$, $`|\operatorname{Re}L|\le0.11`$ and
    $`|\operatorname{Im}L|<\pi`$. At $`R=0.05`$ an independent dense
    sampling found $`|\operatorname{Im}L|\le\pi+0.014`$.
  - So the lifted chain is $`m`$ times the lifted tube, and one period
    gives $`m=1`$.
- *Consequence.* For every weight $`F`$ holomorphic on $`N`$,
  $`\int F\,w`$ over the near-end chain equals $`\int F\,w`$ over example
  36's tube, which is $`(2\pi i)^4M[F]`$. This includes:
  - $`z^p`$ for every complex $`p`$;
  - polynomials in $`\log z`$;
  - the benchmark weights $`\bar F^{(0)},\dots,\bar F^{(3)}`$. They are
    regular at $`z=-1`$, so they are holomorphic near $`L=\pm i\pi`$.

  $`N`$ hugs the unit-circle segment rather than a full strip.
  - On their principal branches, the two-loop weight's polylogarithms
    have cuts on $`\operatorname{Im}L=\pm\pi`$ away from $`z=-1`$.
  - The weight itself continues across those cuts. It is holomorphic on
    $`|\operatorname{Im}L|<3\pi`$ (GATE_6_BOUNDS, section 2).
  - What $`N`$ adds is weights with poles or branch points inside the
    strip, away from the segment.
- *Checks* (criteria fixed before the run).
  - At $`R=0.02`$, for $`z^p`$ at five exponents (one complex),
    $`\log^2z+\pi^2`$ and $`\log^4z`$, both periods over
    $`(2\pi i)^4M[F]`$ are 1 to $`1.4\times10^{-12}`$.
  - An internal review checked independently:
    - sixteen exponents near and away from the integers;
    - five kinematic settings;
    - ten exact forms;
    - the Fourier coefficients of the relation on the cyclic cover;
    - weights with poles outside $`N`$.

    Agreement is to $`4\times10^{-13}`$ or better.
  - The review also gave a cell-by-cell computation of the twisted
    homology of $`X`$: dimensions $`(0,0,1)`$ for a non-trivial monodromy.
- *The far end* (`twisted_cycle.far_end_lifted_periods`; both diagonals
  spacelike). The two corner tori at $`x_3`$ of Proposition T″ (corner 1
  next to the edge $`(2,3)`$, corner 2 next to $`(3,4)`$) lift the same way.
  - *The lift.* At the far end the global cross-ratio is $`z\simeq-1/x`$:
    the chart coordinate at $`x_3`$ of Proposition T⁗ is $`1/z`$, since the
    cyclic relabelling of the twistors inverts the cross-ratio (their
    product is 1 to $`10^{-14}`$). So the lift has the near-end form,
    $`L=i\xi+\operatorname{Log}(z\,e^{-i\xi})`$ with $`x=-e^{-i\xi}`$, cut at
    the cap $`x=1`$. There the transverse circle collapses for both corners
    (for corner 2 to its centre), so the chain is closed.
  - *Orientation.* $`\operatorname{sign}(-J_0)\cdot(-1)\cdot(b,Y,x,q)`$, with
    $`x`$ clockwise, as found before for $`F=1`$.
  - *Two failed runs, kept.* The first took $`z\simeq-x`$ from
    Proposition T⁗ and used $`L=-i\xi+\operatorname{Log}(z\,e^{i\xi})`$. It
    failed: ratios from $`-0.5`$ to $`6.5`$, and $`\operatorname{Im}L`$ up to
    $`\pi+1.71`$. With the lift corrected and the criteria unchanged, the
    pre-set radii $`R_b=0.05`$, $`R_Y=0.02`$ gave ratio 1 but took $`L`$ out
    of $`N`$: $`|\operatorname{Re}L|`$ up to $`0.6`$, and up to $`2.0`$ at the
    second shape, where the quadrature also converged slowly. Both are
    recorded in the scripts.
  - *The check* (second run, criteria fixed before it, radii
    $`R_b=0.002`$, $`R_Y=0.0008`$, the offset $`x_0-x_3`$ computed
    directly). Both corners, at two shapes: ratio 1 to $`3\times10^{-8}`$
    for $`z^p`$ at five exponents (one complex), $`\log^2z+\pi^2`$ and
    $`\log^4z`$; on the quadrature nodes $`|\operatorname{Re}L|\le0.21`$ and
    $`|\operatorname{Im}L|<\pi`$.
  - *Radius.* $`|\operatorname{Re}L|`$ grows like
    $`2\sqrt{2R_Y(1+T)/T}`$, with $`T=t/s`$, so the radii must shrink with
    $`T`$. The family of tori between the two radii stays in $`U`$ (an
    internal review: the smallest invariant along it is bounded below), so
    the class does not change.
  - *Internal review.* An independent implementation, with exact Jacobians
    by automatic differentiation, gives 1 to $`10^{-12}`$ (the
    $`3\times10^{-8}`$ above is finite-difference noise). It checked:
    - the lift against $`-1/x`$, and the degenerate faces at
      $`\xi=\pm\pi`$ for both corners;
    - the orientation from the real chain at four shapes, for both corners;
    - eleven further exponents near and away from the integers, and
      weights with poles outside $`N`$;
    - negative controls (poles inside the torus's range of $`L`$ but off
      the segment), which fail as they should.

    By dense sampling up to the caps, $`|\operatorname{Im}L|\le\pi+5\times10^{-3}`$:
    near a cap $`L`$ is a small disc around $`\pm i\pi`$, inside $`N`$.
  - *The other edge piece.* With both diagonals spacelike the relabelling
    $`i\to i+2`$ is a proper orthochronous rotation, so the second edge
    piece (near end at $`x_4`$, far corners at $`x_1`$) is congruent to the
    first; the review checked it numerically at three shapes. So the
    statement holds at all four cusps. That image belongs to the
    foliation orthogonal to $`x_4-x_3`$, not to the edge piece
    $`-T<\beta<0`$ of the foliation along $`p_1`$. The lifts that
    decomposition needs (near end at $`x_1`$, far end at $`x_4`$) come from
    Lemma O, at $`T'=1/T`$.
  - With a timelike diagonal ($`T<-1`$) corner 2 is centred elsewhere, and
    the function refuses that case.
  - Once closedness and $`L\subset N`$ hold, the period for $`F=1`$ fixes
    the class. The other weights check the set-up of the lift; they are not
    independent evidence.
- *What the radius check does not test.* Independence of the radius $`R`$
  checks only that the family stays in $`U`$, and the quadrature. A chain
  cut at a fixed $`x\ne1`$ has radius-independent periods too, because its
  faces lie in the 3-folds $`x=\text{const}`$, where the 4-form vanishes.
  Closedness comes from $`\rho=0`$ at $`x=1`$.
- *Scope.*
  - This is a homology (a 5-chain on the cover), not a homotopy, and it is
    at $`\eta=0`$ only. For $`\eta\ne0`$, $`\rho^\eta`$ has monodromy
    around the $`\beta`$ and $`y`$ circles. The torus is then not a
    twisted cycle, and it carries $`(e^{2\pi i\eta}-1)^{-2}`$; the
    regularised statement is Lemma T3 below.
  - It covers both ends of both edge pieces, with both diagonals
    spacelike.
  - Proposition T″ assumes $`F`$ holomorphic on a strip. For weights
    holomorphic only on $`N`$, the variant that keeps the bidisc's values
    of $`L`$ in $`N`$ is Lemma T4 below. It gives the compact identity at
    each corner, with explicit radii, at every $`\eta`$. It does not give
    the closed corner chain, whose tails leave $`N`$.
  - It covers the compact chain only. The step from the real chain to it
    is Lemma S's chain.

**Lemma T3 (the corner chains for $`\eta\ne0`$; GATE_6_PROOF, item 7).**
Both diagonals spacelike, $`0<\eta<\tfrac12`$, $`T=t/s>0`$, weights
holomorphic on a strip (as in Propositions T′ and T″). Take the near end
at $`x_2`$ and the two far corners at $`x_3`$ (corner 1 next to the edge
$`(2,3)`$, corner 2 next to $`(3,4)`$), with the weighted charts of
Propositions T‴ and T⁗. Write $`c_\lambda=(e^{2\pi i\lambda}-1)^{-1}`$,
$`(\lambda_1,\lambda_2)=(\eta,\eta)`$ at the near end and $`(2\eta,\eta)`$
at the far corners (the exponents of the cusp divisor and of the edge
divisor), and $`c_c=c_{\lambda_1}c_{\lambda_2}`$.

1. *The chart is exact on the edge divisor.* On the divisor $`E`$ of the
   edge ($`y=0`$ at the near end, $`Y=0`$ at the far corners), for all
   $`\beta`$ (or $`b`$) and $`x`$:

   | | $`a`$ | chart $`z`$ |
   | --- | --- | --- |
   | near end, chart $`(Z_1,Z_2,Z_3,Z_4)`$ | $`\beta/\big((1-\beta)\sqrt T\big)`$ | $`-1/x`$ |
   | corner 1, chart $`(Z_3,Z_2,Z_1,Z_4)`$ | $`\pm\sqrt T\,b/(1-b)`$ | $`-x`$ |
   | corner 2, chart $`(Z_2,Z_3,Z_4,Z_1)`$ | $`\pm\sqrt T\,b/(T+1-b)`$ | $`-x`$ |

   - The corrections in Proposition T⁗ are $`O(\sqrt Y)`$, through $`W`$
     and $`N`$. Its $`O(b)`$ corrections to $`a`$ are the Möbius factors
     above; $`z`$ has none; $`d/(bY)`$ is constant on $`E`$.
   - The global cross-ratio is the inverse of the chart's $`z`$ at
     $`x_3`$, so $`z=-1/x`$ on $`E`$ at every corner. This is the lift of
     "Weights with branches".
   - The reflection $`\nu\to-\nu`$ acts on the chart as
     $`(b,c)\to(-c,-b)`$ at $`x_2`$ and $`(b,c)\to(c,b)`$ at $`x_3`$. So on
     $`E`$ the balanced condition $`|u|=|v|`$ of the chart is a real
     transverse angle $`\vartheta`$.

   *Proof.* The bracket identities of the proof of T⁗, with the exact
   invariants of T″ at $`Y=0`$. Corner 1: $`N=1`$ there, so
   $`x_{04}^2/x_{01}^2=bTN/\big((1-b)(1+bY)\big)\to bT/(1-b)`$ and
   $`z\propto x_{03}^2x_{01}^2/(x_{02}^2x_{04}^2)=-x(1+bY)/(TN)\to-x/T`$.
   Corner 2: $`W=T/(T+1)`$ and $`x_{01}^2=-(1-b/(T+1))`$ there, so
   $`x_{02}^2/x_{01}^2\to bT/(T+1-b)`$ and
   $`z\propto x\,x_{01}^2/\big(W(T+1-b)\big)\to-x/T`$. The near end is the
   same computation with the invariants of T′. $`\blacksquare`$

2. *Each corner chain is a tube over the geometric cycle.* By 1, on $`E`$
   the cycle
   $`C=\{|a|=R_a\}\times\{z\text{ on the unit-circle loop}\}\times(\text{transverse angle})`$
   is a product in $`(\beta\text{ or }b,\ x,\ \vartheta)`$. Its first factor
   is an Apollonius circle: $`|\beta/(1-\beta)|=k`$ with $`k=R_a\sqrt T`$ at
   the near end; $`|b/(1-b)|=k`$ and $`|b/(T+1-b)|=k`$ with
   $`k=R_a/\sqrt T`$ at corners 1 and 2. It is a simple closed curve that
   winds once around the puncture and meets the segment once.
   - Lemma T2 holds for such a curve if it bounds a region inside the disc
     of holomorphy for every $`|Y|\le R_Y`$ ($`|y|\le R`$). That is
     $`k/(1-k)\le R`$ at the near end, $`k/(1-k)\le R_b`$ at corner 1 and
     $`(T+1)k/(1-k)\le R_b`$ at corner 2; it makes $`R_a`$ small, as the
     radii of T″ are.
   - So the curve may replace $`|b|=R_b`$ in Propositions T′ and T″. The
     compact chain of each corner is then the set $`|Y|=R_Y`$ ($`|y|=R`$)
     over $`C`$, for the tubular structure that fixes $`b`$, $`x`$ and the
     angle.
   - One turn of $`Y`$ (of $`y`$ at the near end) sends $`\vartheta`$ to
     $`\pi-\vartheta`$. So this is a tube in the orbifold sense, with fibre
     one turn of $`\sqrt Y`$. At a fixed angle the slit-disc argument of T2
     goes through with the lips identified by $`\vartheta\to\pi-\vartheta`$
     (Lemma P, item 4).
   - Its cap $`x=1`$ is $`\rho=0`$ for every $`Y`$ and every real
     $`\vartheta`$: $`\rho=b^2(1-b)(1-x)Y`$ at corner 1,
     $`|v-v_*|^2\propto b^2(1-x)Y`$ at corner 2,
     $`\rho\propto\beta(1-\beta)(1-x)y`$ at the near end. So it closes in
     $`\sigma=0`$, which Lemma P puts at infinity in $`X'`$.

3. *Consequence for $`\eta\ne0`$.* With that curve $`\gamma`$, Theorem T
   and Proposition T″ read, as locally finite chains in $`Z`$ (with the
   angle) and by Lemma P in $`X'`$:

   ```math
   \text{corner piece}=c_c\,T_C+\sum(\text{one factor }c_\lambda,\ \text{one circle})+\sum(\text{one factor }c_\lambda,\ \text{no circle})+(\text{no factor})+\partial(\dots).
   ```

   - $`T_C`$ is the tube of part 2.
   - The chains with one factor and no circle include the faces
     $`[b_0]\times D_Y`$ and $`D_\gamma\times[R_Y]`$. Their periods are
     zero, but they are chains and are listed.
   - The change of curve is a boundary:
     $`\tilde A_c(\gamma)-\tilde A_c(S_R)=\partial\big(c_{\lambda_1}(D_\gamma-D_R)\times\dots\big)`$.
   - So the regularised local chain $`\tilde A_c`$ of Lemma P is
     $`c_c\,T_C`$ plus chains whose periods have at most a simple pole at
     $`\eta=0`$. The chain identity holds for each $`\eta`$ in
     $`(0,\tfrac12)`$. The pole orders are a statement about $`\eta\to0`$,
     with periods analytic in $`\eta`$ under the hypotheses of T′ and T″.
   - The double-pole part of the period of $`\tilde A_c`$ is that of
     $`c_c\int_CF\omega`$, with the sign of "The sign relative to example
     36". This is for $`T_C`$; example 36's own tube is part 5.

4. *The choice of tube does not matter, given a homotopy.* Let $`T`$ and
   $`T'`$ be 4-chains of the shape of part 2: two circles with monodromies
   $`e^{2\pi i\lambda_1}`$ and $`e^{2\pi i\lambda_2}`$, times the loop closed
   in $`\sigma=0`$, times the angle with its end faces in $`\sigma=0`$. Let
   $`H`$ be a homotopy from $`T`$ to $`T'`$ such that:
   - every intermediate chain has that shape, with its loop ends and angle
     ends in $`\sigma=0`$;
   - $`H`$ lies in $`Z`$ minus the reduced divisors, with $`L`$ in $`N`$,
     and its interior avoids $`\sigma=0`$ (the lift of Lemma P needs this);
   - $`H`$ commutes with the flip $`\vartheta\to\pi-\vartheta`$.

   Cut $`T`$, $`T'`$ and $`H`$ along the base points of the two circles. As
   twisted chains
   $`\partial H=T'-T+(1-e^{2\pi i\lambda_1})H_1+(1-e^{2\pi i\lambda_2})H_2`$,
   with $`H_j`$ the sweep of the cut of circle $`j`$. Hence

   ```math
   c_c\,(T-T')=-\partial(c_cH)-c_{\lambda_2}H_1-c_{\lambda_1}H_2 .
   ```

   - Where the monodromy along a face is $`e^{2\pi i(m\lambda_1+n\lambda_2)}`$,
     $`c_c(e^{2\pi i(m\lambda_1+n\lambda_2)}-1)`$ is a combination of
     $`c_{\lambda_1}`$, $`c_{\lambda_2}`$ and 1 with coefficients analytic
     in $`\eta`$. The monodromies must be exactly these, which Lemma P,
     item 4, gives: an extra sign would leave $`2c_c`$, a double pole.
   - So $`c_c`$ times a tube over $`C`$ is defined modulo boundaries and
     chains whose periods have at most a simple pole, for tubes joined by
     such a homotopy. At $`\eta=0`$ the identity gives only $`T\sim T'`$,
     which is weaker than the statement in $`H_4(U)`$.

5. *The tube of the chart* (the caps included; the avoidance is part 6).
   Example 36's own tube is the tube for the chart's tubular structure:
   $`|r|=R_r`$ with $`(a,z,\theta)`$ fixed, $`b=ru`$, $`c=ra(z+1)/u`$,
   $`d=r^2`$. It is invariant under $`\nu\to-\nu`$, so an equivariant
   homotopy is well posed.
   - Away from the caps it is close to the tube of part 2. Its deviations
     in $`(\beta\text{ or }b,\ x,\ \vartheta)`$ are $`O(R_r)=O(\sqrt{|y|})`$.
     At the near end the distance to the Apollonius circle is
     $`2.5\times10^{-2}`$, $`2.8\times10^{-4}`$, $`3.0\times10^{-6}`$,
     $`2.7\times10^{-8}`$ at $`R_r=10^{-2},10^{-4},10^{-6},10^{-8}`$, and
     $`|\operatorname{Im}\cos^2\vartheta|`$ is $`2.3\times10^{-2}`$,
     $`7.9\times10^{-5}`$, $`1.0\times10^{-6}`$, $`9.4\times10^{-9}`$. One
     turn of $`r`$ is two turns of $`y`$ (or $`Y`$) at all three ends.
   - At the far corners the normal radius differs by a fixed factor:
     $`|Y|/R_r^2`$ is 25.0 to 28.2 at corner 1 and 1.86 to 2.10 at corner
     2, for every $`R_r`$ ($`|d|`$ fixes $`|bY|`$). A radial rescaling, a
     homotopy of the kind in part 4, removes it.
   - One turn of $`r`$ with $`\theta\in[0,\pi)`$ is one turn of $`Y`$ with
     the full circle of $`\vartheta`$. In $`Z`$ this is a 2:1 fold onto
     $`T_C`$, and the two sheets give one copy.
   - *At the caps.* Example 36's tube closes at $`b=c=0`$, where
     $`\nu=0`$ (so $`\sigma=0`$) but $`\kappa\ne0`$: in $`\sigma=0`$, not at
     $`\rho=0`$ ($`|x_{\text{cap}}-1|=1.1\times10^{-4}`$,
     $`1.1\times10^{-8}`$, $`1.1\times10^{-12}`$ at
     $`R_r=10^{-2},10^{-4},10^{-6}`$). Within $`|1-x|=O(R_r^2)`$ of a cap the
     fibre circle shrinks onto an offset point $`\kappa\sim R_r^2`$, so the
     straight homotopy in $`(b,Y,x,\vartheta)`$ is not defined there. Two
     steps join the tubes instead.
   - *H1, a translation.* For each $`(a,r)`$ let $`\delta(a,r)`$ be the
     vector from the cap point (the chart point $`(a,0,0,r^2)`$) to the
     vertex $`\zeta=\zeta'=0`$ of the cone $`P=0`$ with the same resolved
     $`(b,Y)`$ ($`\kappa`$ at the centre, $`\nu=0`$, $`x=1`$). Move the whole
     fibre over $`(a,r)`$ by $`t\,\delta(a,r)`$, $`0\le t\le1`$.
     - $`\delta`$ is rational in $`(a,d)`$ (the chart, the resolution, and
       its inverse at $`\sqrt P=0`$), so holomorphic, and
       $`O(d)=O(R_r^2)`$. $`|\delta|/|d|`$ is 0.0647, 1.98 and 0.881 at the
       near end and corners 1 and 2, constant to $`2\times10^{-10}`$
       between $`R_r=10^{-5}`$ and $`10^{-6}`$. At corner 2 it also has an
       $`\alpha`$-component.
     - The reflection $`\nu\to-\nu`$ fixes the cap point and the vertex, so
       $`\delta`$ has no $`n`$-component. Since $`\delta`$ depends only on
       $`(a,d)`$, which the reflection fixes, H1 is a pointwise map that
       commutes with it. It descends to $`Z`$ and respects the gluing.
     - It leaves $`\nu`$, and so $`\sigma=\nu^2+\mu`$, unchanged, so the
       loop ends and the angle ends stay in $`\sigma=0`$.
     - The interior stays off $`\sigma=0`$ and the monodromies are kept as
       long as the divisors are avoided. Part 6 proves this for small
       $`R_r`$, with part 4 read in $`(\kappa,\sigma)`$.
     - After it the cap lies at $`x=1`$, $`\rho=0`$, and the transverse curve
       at fixed $`(a,z,r)`$ winds once round $`\rho=0`$ down to the cap.
   - *H2, a straight homotopy in the resolved coordinates* to the tube of
     part 2. With $`m`$ the Möbius coordinate of the end
     ($`\beta/(1-\beta)`$, $`b/(1-b)`$, $`b/(T+1-b)`$), put
     $`m_t=m\,(k/|m|)^t`$, $`Y_t=Y(R/|Y|)^t`$,
     $`x_t=\hat x\,(x/\hat x)^{1-t}`$ and
     $`\vartheta_t=\operatorname{Re}\vartheta+i(1-t)\operatorname{Im}\vartheta`$.
     - $`\hat x`$ is the point of the loop of part 2 with the same chart
       $`z`$.
     - $`\vartheta`$ is defined by $`e^{2i\vartheta}=\zeta/\zeta'`$, for
       the centred transverse coordinates $`\zeta=\kappa+i\nu`$,
       $`\zeta'=\kappa-i\nu`$.
     - $`\sqrt P`$ is continued from $`\zeta e^{-i\vartheta}`$, with the
       principal root of $`P_t/P_0`$.

     Its properties:
     - Moving $`\vartheta`$ by $`\pi`$ leaves the Cartesian point
       unchanged. Exchanging $`\zeta`$ and $`\zeta'`$ sends $`\vartheta_t`$
       to $`-\vartheta_t`$ with $`\sqrt{P_0}`$ fixed, so H2 commutes with
       $`\nu\to-\nu`$. It also commutes with the flip, which is affine and
       real in $`\vartheta`$.
     - $`|\sin\vartheta_t|\ge|\sin\operatorname{Re}\vartheta|`$, since
       $`|\sin(u+iv)|^2=\sin^2u+\sinh^2v`$. So $`\sin\vartheta_t\ne0`$ in the
       interior wherever $`\operatorname{Re}\vartheta\in(0,\pi)`$ there.
     - At the angle ends $`\vartheta_t`$ is 0 or $`\pi`$ exactly, and at the
       caps $`x_t=1`$ for every $`t`$.
     - At $`t=1`$ the chain is the tube of part 2 exactly, with $`R`$ the
       value of $`|Y|`$ at one reference point of example 36's tube.
     - The end map has degree 2 onto $`T_C`$ in $`Z`$. On the
       $`(a,r)`$-torus, $`\arg m`$ winds once in $`a`$ and not in $`r`$,
       and $`\arg Y`$ winds twice in $`r`$ (and $`0`$ or $`-1`$ times in
       $`a`$, at the near end or the corners). This is the 2:1 fold above,
       counted once by Lemma P's two sheets.
     - The sign of the end map is the one fixed at $`\eta=0`$ in "The sign
       relative to example 36", since the homotopy lies in $`U`$ and the
       period is not zero.
   - *Proved:* the ends stay in $`\sigma=0`$; the compatibility with the
     flip; the caps; the landing on $`T_C`$.
   - *Proved in part 6, for small $`R_r`$:*
     - that H1 and H2 avoid the divisors and keep $`L`$ in $`N`$;
     - that $`x_t\ne1`$ and $`\operatorname{Re}\vartheta_t\in(0,\pi)`$ in
       the interior;
     - that $`P_t/P_0`$ stays off the cut of the root
       ($`|\arg|\le0.0023`$ at $`R_r=10^{-4}`$, 0.037 at $`10^{-3}`$);
     - the covering.

6. *The conditions of part 4 for H1 and H2* (proved for small $`R_r`$;
   reviewed internally, with corrections). Fix $`T`$, $`\eta`$, the strip
   margin $`\delta_0`$ and radii $`R_a`$, $`R_b`$, $`R_Y`$ admissible for
   part 2. There is $`R_0>0`$, depending on these, such that for
   $`0<R_r<R_0`$ H1 and H2 satisfy the conditions of part 4, read as below,
   and the end map of H2 is a local diffeomorphism of degree 2.
   - *How the conditions are read for H1.* H1 moves $`x_\parallel`$
     ($`\kappa`$, and $`\alpha`$ at corner 2) at fixed $`\nu`$.
     - Next to a cap it passes through $`\rho=0`$ with $`\sigma\ne0`$: there
       the centred transverse coordinate $`\zeta`$ or $`\zeta'`$ vanishes,
       $`x=1`$, and $`\vartheta`$ is infinite.
     - This happens at every end, on a three-dimensional set next to the
       cap. At $`T=5.59`$ it reaches $`|z+1|`$ of about $`0.09`$, $`65`$ and
       $`8\,R_r^2`$ at the near end and corners 1 and 2.
     - It is not a divisor. On the reduced space $`Z`$, in coordinates
       $`(\alpha,\beta,\kappa,\sigma)`$, the form is
       $`c_\eta\sigma^{\eta-1/2}f(L)`$ over the invariants, and $`\rho`$
       enters only through them. In $`(\rho,\vartheta)`$ the factor
       $`\rho^\eta\sin^{2\eta}\vartheta`$ is $`\sigma^\eta`$, and a loop
       round $`\rho=0`$ at fixed $`\sigma\ne0`$ has no monodromy.

     So part 4 is read with $`(\kappa,\sigma)`$ in place of
     $`(\rho,\vartheta)`$, with the same blow-ups in $`b`$ and $`Y`$, which
     is the space Lemma P lifts from. Monodromies are homotopy invariant on
     $`Z`$ minus $`\sigma=0`$ and the divisors, so the cutting along the
     circles goes through. The conditions are: no zero of an invariant,
     $`L`$ in $`N`$, and $`\sigma\ne0`$ in the interior.

     The condition $`x\ne1`$ matters where the chain is written in
     $`(\rho,\vartheta)`$, that is along H2, where $`x_t=1`$ would give
     $`P_t=0`$ and so $`\sigma=0`$.
   - *One chart for the whole tube.* Put $`(b,c,d)=(ru,rv,r^2)`$ in the
     chart: the chart of the weighted blow-up at the orbifold point of its
     fibre.
     - Example 36's tube is $`|a|=R_a`$, $`|r|=R_r`$, $`uv=a(z+1)`$ with
       $`z`$ on the loop, and $`|u|=|v|`$. Its cap is $`u=v=0`$, and it
       lies in
       $`K=\{|a|=R_a,\ |u|,|v|\le\sqrt{2R_a},\ |a-uv|\ge R_a/2,\ 0\le t\le1\}`$,
       since $`a-uv=-az`$ there.
     - At the near end $`ad-bc=r^2(a-uv)`$ is proportional to
       $`x_{02}^2`$, so $`uv=a`$ is excluded. At the corners $`Y/r^2`$ is a
       unit on all of $`K`$.
     - The chart point, the shift $`t\,\delta(a,r^2)`$ and the normalised
       resolved coordinates $`m`$, $`Y/r^2`$, $`x`$, $`\zeta/r`$,
       $`\zeta'/r`$ are holomorphic in $`(a,r,u,v,t)`$ near $`r=0`$ on
       $`K`$. The transverse coordinates vanish on the edge line
       $`b=c=d=0`$.
     - So on the tube and along H1 each of them is within $`C|r|`$ of its
       value at $`r=0`$, with $`C`$ independent of $`R_r`$, the cap
       included.
   - *The values at $`r=0`$.*
     - By part 1, $`|m|=k`$ and $`x=\hat x(z)`$.
     - A change of $`b`$ (of $`c`$) on the edge moves the point in the
       $`\alpha`$-plane ($`\beta`$-plane) through it, whose transverse
       direction is $`e\pm in`$. So $`\zeta/r=g(a)u+O(r)`$ and
       $`\zeta'/r=g'(a)v+O(r)`$.
     - With part 1's reflection, $`e^{2i\vartheta}=e^{2i(\theta-\theta_0)}`$
       where $`|u|=|v|`$.
     - These values do not depend on $`t`$. The shift is one vector for
       the whole fibre, of size $`O(r^2)`$, and it gives the cap point the
       same $`(b,Y)`$ at $`t=0`$ and $`t=1`$.
     - $`b`$ is linear in the point, so it does not move. $`Y`$ is
       quadratic, so along the segment it moves by $`O(r^4)`$ at the cap,
       and by $`O(r^3)`$ at the other points of the fibre, which lie within
       $`O(r)`$ of it.
     - $`\zeta`$ and $`\zeta'`$ move by $`O(r^2)`$.
   - *The cap.* After H1, $`\zeta=\zeta'=0`$ at $`u=v=0`$ (the vertex).
     - So $`1-x`$, a unit times $`\zeta\zeta'/r^2`$, vanishes to second
       order in $`(u,v)`$. So does $`1-\hat x`$, which is $`uv/(uv-a)`$ at
       the near end and $`uv/a`$ at the corners.
     - Since $`x-\hat x`$ also vanishes at $`r=0`$, $`x-\hat x=r\,N`$ with
       $`N`$ holomorphic and of second order in $`(u,v)`$.
     - On the tube $`|u|^2=|v|^2=|uv|`$ and $`|1-\hat x|\ge|uv|/(3R_a)`$, so

       ```math
       |x-\hat x|\le C\,R_r\,|1-\hat x| .
       ```
   - *$`x_t\ne1`$.* With $`\log\hat x`$ on the loop's branch:
     - $`\operatorname{dist}(\log\hat x,2\pi i\mathbb Z)\ge c\,|1-\hat x|`$;
     - $`|\log(x/\hat x)|\le C'R_r|1-\hat x|`$.

     For $`C'R_r<c`$ the segment from $`\log x`$ to $`\log\hat x`$, on which
     $`\log x_t`$ runs, avoids $`2\pi i\mathbb Z`$.
   - *$`\operatorname{Re}\vartheta_t\in(0,\pi)`$.*
     - At the angle ends $`\nu=0`$, so $`\vartheta`$ is 0 or $`\pi`$
       exactly.
     - In Plücker form, after H1,
       $`e^{2i\vartheta}e^{-2i(\theta-\theta_0)}-1`$ is $`r`$ times a
       combination of $`u`$ and $`v`$ with coefficients holomorphic in
       $`a`$, plus $`O(r^2)`$. It is smooth in $`(a,r,u,v)`$ and in the
       phase $`u/v`$.
     - With $`u=|u|e^{i\theta}`$ and $`v=|v|e^{i(\varphi-\theta)}`$,
       $`\partial_\theta=i(u\partial_u-v\partial_v)`$ on holomorphic
       functions, bounded also as $`|u|\to0`$. So the $`\theta`$-derivative
       of $`\vartheta-(\theta-\theta_0)`$ is $`O(R_r)`$.
     - The linear coefficients are the centred transverse coordinates of
       the cusp $`x_4`$ (near end) or $`x_1`$ (corners). At corner 1,
       $`x_1=x_2-p_1`$ lies on the frame's axis, so the deviation there is
       $`O(R_r^2)`$.
     - Hence
       $`|\vartheta-(\theta-\theta_0)|\le CR_r\min(\theta-\theta_0,\pi-\theta+\theta_0)`$,
       and $`\operatorname{Re}\vartheta_t=\operatorname{Re}\vartheta\in(0,\pi)`$
       inside. Then $`|\sin\vartheta_t|\ge|\sin\operatorname{Re}\vartheta|>0`$.
   - *$`\sigma\ne0`$ in the interior.*
     - Along H1, $`\sigma=\nu^2`$ does not depend on $`t`$. So it is
       nonzero in the interior because it is nonzero at $`t=1`$, the case
       $`t=0`$ of H2.
     - Along H2, $`\sigma_t`$ is a unit times $`P_t\sin^2\vartheta_t`$, and
       $`P_t`$ is a unit times $`(1-x_t)Y_t`$. Both factors are nonzero by
       the two items above.
   - *$`P_t/P_0`$ off the cut.* $`P_t/P_0`$ is the product of three
     factors:
     - a Möbius factor, positive up to $`1+O(R_r)`$;
     - $`Y_t/Y=(R/|Y|)^t>0`$;
     - $`(1-x_t)/(1-x)`$, which is $`1+O(R_r)`$ by the cap estimate.

     So $`\arg(P_t/P_0)=O(R_r)`$.
   - *The invariants.* By Propositions T′ and T″ each invariant is a
     monomial in $`\beta`$ or $`b`$, $`y`$ or $`Y`$, and $`x`$, times a unit.
     - The units are:
       - $`1+y`$, $`1-\beta`$ and $`x_{04}^2/t`$ at the near end;
       - $`1-b`$, $`1+bY`$ and $`N`$ at corner 1;
       - $`T+1-b`$, $`W`$ and $`x_{01}^2`$ at corner 2.
     - On $`E`$ they are $`(1,1-\beta,1-\beta)`$, $`(1-b,1,1)`$ and
       $`(T+1-b,\,T/(T+1),\,-(T+1-b)/(T+1))`$.
     - Along both homotopies $`|Y|=O(R_r^2)`$ and $`\sqrt P=O(R_r)`$, so
       each unit stays within $`O(R_r)`$ of its value on $`E`$, and is
       nonzero. (T′'s assumption $`|x|=1`$ is not needed.)
     - The monomial coordinates are nonzero along H2: moduli are
       interpolated geometrically at fixed argument, and $`x_t`$ runs on
       the logarithmic segment.
     - Along H1 each invariant is $`r^k`$ times a function that at $`r=0`$
       does not vanish and does not depend on $`t`$. So
       $`I_t/I_0=1+O(R_r)`$.
   - *$`L`$ in $`N`$.* At every end $`L=\log(-1/x)+\log(\text{units})`$
     (T′, T″), and the units' combination equals 1 on $`E`$. So
     $`L=\log(-1/x)+O(R_r)`$ on both tubes and along both homotopies.
     There $`\operatorname{Re}\log(-1/x)=O(R_r)`$, and
     $`|\operatorname{Im}\log(-1/x)|\le\pi+O(R_r)`$ on the loop's branch,
     so $`L`$ is in $`N`$ for small $`R_r`$.
   - *The covering.* Take the parameter domain: the torus of
     $`(\arg a,\arg r)`$ at fixed $`\theta`$, times
     $`[\theta_0,\theta_0+\pi]`$.
     - At $`r=0`$ the end map
       $`(\arg a,\theta,\arg r)\mapsto(\arg m,\operatorname{Re}\vartheta,\arg Y)`$
       is $`(\arg m_0(a),\ \theta-\theta_0,\ 2\arg r+\arg\hat Y)`$.
     - It is triangular with diagonal $`(1,1,2)`$. So it has degree 2,
       relative to the angle ends, and is a local diffeomorphism.
     - The end map is $`C^1`$-close to it, uniformly, and takes angle ends
       to angle ends. So for small $`R_r`$ it has the same degree and is a
       local diffeomorphism.

   No explicit $`R_0`$ is given. The checks below pass, but they do not
   bound $`R_0`$. They pass:
   - at $`R_r=10^{-3}`$ to $`10^{-5}`$ at $`T=2.66`$, with one scaling
     criterion failed (corner 1's angle deviation is $`O(R_r^2)`$);
   - at $`10^{-3}`$ at $`T=0.41`$;
   - from $`2\times10^{-3}`$ to $`3\times10^{-6}`$ at $`T=5.59`$ (internal
     review).

   *No explicit $`R_0`$ is needed for the conclusion.* The conclusion is a
   statement about classes, modulo boundaries and chains whose periods have
   at most a simple pole, and any $`R_r<R_0`$ serves; for such $`R_r`$ the
   class does not depend on $`R_r`$.
   - The radial family $`r\mapsto T_{36}(r)`$ of example 36's tubes, with
     $`|r|`$ between two radii and $`\arg r`$, $`(a,z,\theta,u,v)`$ fixed, is
     a homotopy of part 4's kind wherever each $`T_{36}(r)`$ meets part 4's
     conditions. Its intermediate chains have part 2's shape, and $`|r|`$
     enters neither the flip nor $`\nu\to-\nu`$.
   - So the conclusion holds for every $`R_r`$ in an interval $`(0,r^*)`$
     on which those conditions hold. Part 6 includes $`t=0`$ of H1, so
     $`r^*\ge R_0`$. No check tests a whole interval of radii; $`r^*`$ is
     not computed.
   - An explicit $`R_0`$ would tie the sampled checks at fixed $`R_r`$ to
     the proof. They remain checks.

*Checks of the caps* (criteria fixed before the run; the '--' square at
angle 1.1, $`T=2.66`$; 50 digits).
- *Radii.*
  - $`R_a=0.02,0.07,0.02`$ at the near end and corners 1 and 2. The
    Apollonius discs have radii 0.034, 0.045 and 0.045, inside
    $`|\beta|\le0.05`$ and $`|b|\le R_b=0.05`$. That these are admissible
    for T′ and T″ is assumed; the values of $`|\operatorname{Re}L|`$
    below are consistent with it.
  - $`R_r\in\{10^{-4},10^{-5}\}`$, small against $`R_a`$, because the
    deviations from the tube of part 2 are $`O(\sqrt{|Y|}/|b|)`$. At
    $`R_a=0.02`$, $`R_r=10^{-3}`$, corner 1, $`x`$ is off its value on
    $`E`$ by 0.028.
- *Samples.*
  - 16 points $`(a,r)`$;
  - 23 values of $`z`$, including $`|z+1|`$ from 1 down to $`R_r^4`$ on
    both sides of the cap;
  - 13 angles, including both ends;
  - 5 and 7 values of $`t`$.
- *Along H1 and H2* (344 448 points):
  - every invariant changes by a factor within $`e^{\pm0.085}`$ (bound
    $`e^{\pm1}`$, in modulus and phase);
  - $`|\operatorname{Re}L|\le0.0022`$ and
    $`|\operatorname{Im}L|\le\pi+5.5\times10^{-7}`$, with $`L`$ continued
    along the loop (bound $`N`$: 0.3 and $`\pi+0.05`$);
  - in the interior $`|1-x_t|`$ is never below the smaller of its end
    values (bound one half).
  - The same criterion on $`|\sin\vartheta_t|`$ cannot fail, since
    $`\operatorname{Re}\vartheta_t`$ does not depend on $`t`$. It is not
    counted as evidence.
- *Windings after H1.* 552 windings: the winding of $`\zeta/\zeta'`$ over
  the full angle is 2, down to $`|z+1|=R_r^4`$, with
  $`|\operatorname{Im}\vartheta|\le3.6\times10^{-5}`$.
- *Jacobians.* 24 288 Jacobians of
  $`(\arg m,\operatorname{Re}\vartheta,\arg Y)`$ in
  $`(\arg a,\theta,\arg r)`$:
  - $`|\det|`$ from 1.998 to 2.002, with one sign at each end (bound
    $`[0.5,8]`$);
  - this tests $`|\det|`$ and the diagonal windings. The off-diagonal
    windings and the degree above are from the internal review.
- *The cap after H1.* It is at $`|1-x|\le10^{-30}`$, and $`\delta`$ has no
  $`n`$-component to $`10^{-30}`$.
- *Controls*, which must fail: without H1 the winding is not 2 at all 96
  samples with $`|z+1|\le R_r^3`$, and the Jacobian criterion fails at all
  4 224 such samples.
- *Internal review* (independent scripts, criteria fixed before each run):
  - the reflection from Minkowski space is $`(a,-c,-b,d)`$ at $`x_2`$ and
    $`(a,c,b,d)`$ at $`x_3`$, to $`2\times10^{-53}`$;
  - $`\delta`$ rebuilt from the invariants at the near end agrees to
    $`10^{-52}`$;
  - denser sampling, every third of a decade of $`|z+1|`$ down to
    $`10^{-20}`$ at 21 angles, with an exact test that $`\log x_t`$
    avoids $`2\pi i\mathbb Z`$: the smallest distance ratio is 0.976;
  - $`R_r=10^{-3}`$ passes every criterion at every end
    ($`|\operatorname{Re}L|\le0.033`$);
  - $`T=0.41`$ at $`R_a=0.05,0.02,0.015`$ passes
    ($`|\operatorname{Re}L|\le0.0021`$).
- *Record.*
  - The first run stopped at corner 1 on a division by zero. The script
    put the angle ends at $`\theta=(\arg(a(z+1))+\pi)/2`$ at every end,
    which is right at $`x_2`$ only. At $`x_3`$ the reflection is
    $`(b,c)\to(c,b)`$ (part 1), so the ends are at $`\arg(a(z+1))/2`$, and
    an "interior" sample fell on $`\nu=0`$.
  - The second run corrected the angle ends, with the criteria unchanged.
    A first attempt at it was cut off by the end of a session after the
    near end and gave no result.
  - The internal review found that the draft gave a wrong reason for H1
    commuting with the flip, presented $`\sin\vartheta_t\ne0`$ as proved,
    counted the sine criterion as evidence, and did not state the degree
    or the scope.

*Checks of part 6* (criteria fixed before each run).
- *Scaling.*
  - Setting: the '--' square at angle 1.1 ($`T=2.66`$), 40 digits,
    $`R_r=10^{-3},10^{-4},10^{-5}`$. Samples: 6 points $`(a,r)`$; 18 values
    of $`z`$, with $`|z+1|`$ from 1 down to $`R_r^4`$; 9 angles.
  - Every bound holds. At $`R_r=10^{-3}`$ the largest values are:
    - $`|\log(x/\hat x)|`$ over the distance to $`2\pi i\mathbb Z`$: 0.016;
    - $`|\arg(P_t/P_0)|`$: 0.015;
    - the invariants along H1: within $`e^{\pm0.018}`$.
  - The cap ratio, $`x/\hat x`$, the invariants along H1 and $`L`$ along
    both homotopies scale with slope 1.00 in $`R_r`$, at every end.
    $`|\partial_c\zeta|/|\partial_b\zeta|`$ at the cap scales with slope
    2.0.
  - *Failed:* at corner 1 the angle deviation has slope 2.0, against the
    pre-set interval $`[0.8,1.2]`$. The criterion fixed the order instead
    of testing a bound. The review traced this to the linear term that
    vanishes at corner 1.
  - Control: without H1 the cap ratio at $`|z+1|\le R_r^3`$ is between 57
    and $`5\times10^6`$, so it fails, as required.
- *Internal review*, with its own code ('--' square at angle 0.8,
  $`T=5.59`$).
  - *Laurent test in $`r`$* of the normalised coordinates on $`K`$: the
    negative coefficients are at most $`10^{-35}`$ relative. It found the
    counterexample $`uv=a`$ at the near end ($`x_{02}^2=0`$, $`Y\equiv0`$),
    which gave the corrected $`K`$.
  - *Scaling*, constant from $`R_r=2\times10^{-3}`$ to $`3\times10^{-6}`$,
    at the near end, corner 1 and corner 2:
    - $`|x-\hat x|/|1-\hat x|`$: 0.92, 24.0 and 9.37 times $`R_r`$;
    - $`|L-\log(-1/x)|`$: at most 0.89, 23.8 and 9.4 times $`R_r`$;
    - the end map's Jacobian: within 0.88, 22.6 and 9.0 times $`R_r`$ of
      the one at $`r=0`$, with $`\det`$ in $`[1.995,2.005]`$ and the stated
      windings.
  - *Crossings* of $`\rho=0`$ along H1, at all three ends (48, 108 and 100
    samples): $`x=1`$ there, $`\nu\ne0`$, and the invariants move by at most
    $`1.2\times10^{-5}`$.
  - *Controls*, which fail as required: without H1 the cap ratio is at
    least 296, and $`\vartheta(\pi)\ne\pi`$ at every deep sample.
  - *Its own failed criteria*, kept:
    - a Laurent criterion with no floor, which failed on two components of
      the shift that are identically zero;
    - a relative error at a point where $`\hat x\approx10^{-51}`$ (the
      absolute error is $`3.7\times10^{-43}`$);
    - two precision thresholds, $`10^{-35}`$ and $`10^{-30}`$, missed by
      rounding (at 90 digits the same quantities are $`9\times10^{-75}`$ and
      $`2\times10^{-66}`$).
- *Record.*
  - The earlier checks of the caps did not test $`x\ne1`$ along H1. The
    crossing of $`\rho=0`$ was found while preparing this part.
  - The draft of part 6:
    - included $`uv=a`$ in $`K`$;
    - derived the angle at $`r=0`$ from part 1, which gives only that
      $`\vartheta`$ is real where $`|u|=|v|`$;
    - placed the crossing set at the near end only;
    - read the checks as a bound on $`R_0`$.

*What it settles.* For weights holomorphic on a strip, both diagonals
spacelike and $`0<\eta<\tfrac12`$: each $`\tilde A_c`$ is $`c_c`$ times the
tube over $`C`$ in the resolved coordinates (exact on $`E`$), modulo
boundaries and chains whose periods have at most a simple pole, at the
near end and at both far corners. Any tube joined to it by a homotopy of
the kind in part 4 gives the same. Example 36's own tube is joined to
such a tube at all three ends, the caps included, by the homotopy of
part 5. This holds at radii admissible for part 2, with $`R_r`$ small
against $`R_a`$.
- The translation is exact.
- The straight homotopy lands on $`T_C`$ exactly, with degree 2 (the
  fold).
- That the homotopy avoids the divisors and $`\sigma=0`$ and keeps $`L`$
  in $`N`$ is proved for $`R_r`$ below some $`R_0`$ (part 6, with part 4
  read in $`(\kappa,\sigma)`$ along H1). It is also checked at samples, at
  $`T=2.66`$, $`0.41`$ and $`5.59`$ (the radii are listed at the end of
  part 6).

*What it does not settle.*
- An explicit $`R_0`$. It is not needed for the conclusion (part 6, after
  the checks): any $`R_r<R_0`$ serves, and the class does not depend on
  $`R_r`$ there.
- Weights holomorphic only near the segment. For them Lemma T4 below
  gives the compact identity at each corner, but not the statement for the
  closed chain $`\tilde A_c`$.
- The hypotheses of Lemma P's consequence.

*Checks* (criteria fixed before each run):
- `twisted_cycle.edge_divisor_chart_check`, from the twistor chart (not
  from the invariants), at the far corners: at $`|Y|=10^{-10}`$,
  $`|b|\in\{0.1,0.25\}`$, 30 random points per case, the spread of
  $`a\cdot(\text{Möbius})/b`$ is at most $`4.2\times10^{-5}`$, its square
  matches $`T`$ to $`1.2\times10^{-5}`$, and $`|z/x+1|\le6.0\times10^{-5}`$.
  The linear form of T⁗ misses by up to 0.36 (the control). The spreads
  fall by 9.6 to 10.3 between $`|Y|=10^{-8}`$ and $`10^{-10}`$ (the
  $`\sqrt Y`$ law).
- An internal review rebuilt the square, the twistors and the chart at
  50 to 80 digits, independently of the double-precision code, at all three
  ends ($`|b|`$, $`|\beta|`$ up to 0.4). The deviations fall like
  $`\sqrt{|Y|}`$: $`1.5`$–$`5.6\times10^{-10}`$ at $`|Y|=10^{-20}`$,
  $`1.8`$–$`4.9\times10^{-20}`$ at $`10^{-40}`$. The limits are $`1/\sqrt T`$
  at the near end and $`\sqrt T`$ at both corners. The global $`z`$ times
  the chart $`z`$ at $`x_3`$ is 1 to $`10^{-50}`$, and the reflection acts
  as stated to $`10^{-51}`$. In exact arithmetic (sympy, $`T=4`$, corner 2,
  $`Y=0`$): $`x_{01}^2/|s|=-(1-b/5)`$, $`x_{02}^2/|s|=-4b/5`$, chart
  $`z=-x`$.
- The same review found the draft's "item 7 settled" too strong (the caps,
  and weights with branches); the statement above is the corrected one.

**Lemma T4 (weights holomorphic only near the segment; GATE_6_PROOF,
item 7).** Keep the setting of Lemma T3, but do not ask $`f`$ to be
holomorphic on a strip or to have any growth.
- *The weights.* Let $`\Sigma_0=\{i\varphi:|\varphi|\le\pi\}`$ be the
  unit-circle segment, and for $`r>0`$ let
  $`\mathcal N_r=\{L:\operatorname{dist}(L,\Sigma_0)\le r\}`$, a convex
  stadium. Suppose the germ of $`f`$ on $`\Sigma_0`$ continues
  holomorphically to an open set $`U\supset\mathcal N_r`$. On
  $`\mathcal N_r`$ the continuation is single-valued, because
  $`\mathcal N_r`$ is convex.
- This covers weights $`F(z)`$ with branches, through $`f(L)=F(e^L)`$
  continued from the segment. Their poles and branch points may lie
  inside the strip $`|\operatorname{Im}L|<\pi`$, away from the segment.
- *Notation.* Put $`\Delta=L-\log(-1/x)=L-i\varphi`$, with
  $`x=-e^{-i\varphi}`$ on $`\ell`$, and $`c=2\sqrt{T(1+T)}`$. Let $`s`$ be
  the transverse term:
  - $`\sqrt\rho\cos\vartheta`$ at the near end (Proposition T′);
  - $`\sqrt P\cos\vartheta`$ at corner 1 and $`\sqrt{P_2}\cos\vartheta'`$ at
    corner 2 (Proposition T″).

1. *The values of $`L`$ on the bidisc.*
   - *Radii.* $`R_\beta,R_y<1`$ at the near end; $`R_b,R_Y<1`$ at the
     corners.
   - *The bound.* On the closed bidisc ($`|\beta|\le R_\beta`$,
     $`|y|\le R_y`$, or $`|b|\le R_b`$, $`|Y|\le R_Y`$) we have
     $`|\Delta|\le\bar\Delta`$ for every $`x`$ on $`\ell`$ and every complex
     $`s`$ with $`|s|^2\le\bar\rho`$ (resp. $`\bar p_1`$, $`\bar p_2`$),
     real angles included. Here:

     | end | $`\bar\Delta`$ | needs |
     | --- | --- | --- |
     | near | $`-\log(1-R_y)-\log(1-\bar q)`$ | $`\bar q<1`$ |
     | corner 1 | $`-\log(1-\bar q_1)-\log(1-R_bR_Y)`$ | $`\bar q_1<1`$ |
     | corner 2 | $`-\log(1-\bar q_2)`$ | $`\bar v<1`$, $`\bar q_2<1`$ |

     with
     - $`\bar\rho=2R_\beta(1+R_\beta)R_y`$ and
       $`\bar q=\big[R_y(1+2R_\beta)(1+R_\beta/T)+\bar\rho/T+(c/T)\sqrt{\bar\rho}\,\big]/(1-R_\beta)`$;
     - $`\bar p_1=2(1+R_b)R_Y`$ and
       $`\bar q_1=(1+\tfrac1T)R_Y(1+2R_b)+\tfrac cT\sqrt{\bar p_1}+\tfrac{R_b}T\big(\bar p_1+R_Y(1+2R_b)\big)`$;
     - $`k=\sqrt{T/(T+1)}`$, $`\bar p_2=2R_Y(T+1+R_b)/(T+1)`$,
       $`d_r=2k\sqrt{\bar p_2}+\bar p_2`$,
       $`d_a=(R_bd_r+c\sqrt{\bar p_2})/(T+1-R_b)+R_Y`$,
       $`d_W=(1+R_b)d_a+R_bd_r`$, $`\bar w=d_W(T+1)/T`$,
       $`\bar v=R_bd_W(T+1)/(T+1-R_b)`$ and
       $`\bar q_2=(\bar w+\bar v)/(1-\bar v)`$.
   - *On the edge divisor.* At the points of the chains $`s`$ vanishes on
     the edge divisor ($`y=0`$ or $`Y=0`$), and so does $`\Delta`$, for
     every $`\beta`$ or $`b`$ (part 1 of Lemma T3).
   - *Size.* $`\bar\Delta=O(\sqrt{R_Y})`$ (or $`O(R_y+\sqrt{R_\beta R_y})`$),
     with no term in $`R_b`$ or $`R_\beta`$ alone, since $`\Delta`$
     vanishes on the divisor. The leading coefficient still depends on
     $`R_b`$:
     - at corner 1 the bound's leading term is
       $`\sqrt{1+R_b}\cdot2\sqrt{2R_Y(1+T)/T}`$;
     - at corner 2 the supremum's is
       $`(1+R_b)\sqrt{(T+1)/(T+1+R_b)}\cdot2\sqrt{2R_Y(1+T)/T}`$, and the
       bound's is larger;
     - the internal review measured both factors, for the supremum, to
       $`10^{-4}`$;
     - as $`R_b\to0`$ both tend to the growth found at $`\eta=0`$ ("Weights
       with branches", *Radius*).

     Near the caps the image is narrower: $`|\Delta|=O(R_Y)`$ at $`x=1`$.
     So the stadium is conservative.
   - *At the near end* the term $`-\log(1-\beta)`$ of $`L`$ cancels against
     the factor $`1-\beta`$ of $`r`$. That accounts for one of the two
     $`\arcsin R`$ in Proposition T′'s strip condition,
     $`\pi+2\arcsin R+\arcsin\delta(R)+\delta_0`$.
2. *The compact identity.* Let $`\bar\Delta\le r`$. Write $`(R_1,R_2)`$
   for $`(R_\beta,R_y)`$ at the near end and $`(R_b,R_Y)`$ at the corners,
   and $`(\lambda_1,\lambda_2)`$ for their exponents ($`(\eta,\eta)`$ and
   $`(2\eta,\eta)`$), with $`c_\lambda`$ and $`c_c`$ as in Lemma T3. Then
   at each end, for the integrand of T′ (or T″) and as chains carrying
   the branches of the powers and of $`f`$,

   ```math
   (0,R_1]\times(0,R_2]\times\ell=c_c\,S_{R_1}\times S_{R_2}\times\ell-c_{\lambda_2}[R_1]\times D_{R_2}\times\ell+c_{\lambda_1}D_{R_1}\times[R_2]\times\ell+\partial\big(c_c\,(S_{R_1}\times D_{R_2}-D_{R_1}\times S_{R_2}+D_{R_1}\times\partial D_{R_2})\times\ell\big).
   ```

   - Every chain in it lies over the closed bidisc.
   - On the two chains with one factor a coordinate is fixed, so the form
     restricts to zero there. So the rectangle's period is $`c_c`$ times
     the torus's.
   - At $`\eta=0`$ the torus period is $`(2\pi i)^3M[F]`$, with
     $`M[F]=\frac1{2\pi}\int_{-\pi}^{\pi}f(i\varphi)\,d\varphi`$.
   - Lemma T3's Apollonius curve may replace $`S_{R_1}`$ where it is
     admissible for part 2 of Lemma T3 with these radii (at the near end,
     $`k/(1-k)\le R_\beta`$). Then the torus is $`T_C`$.
3. *The join to example 36's tube.* Read parts 4 and 6 of Lemma T3 with
   $`U`$ in place of $`N`$.
   - Along H1 and H2, part 6 gives $`L=\log(-1/x)+O(R_r)`$. So $`L`$ stays
     in $`U`$ for $`R_r`$ below an $`R_0`$ that now depends on
     $`\operatorname{dist}(\Sigma_0,\partial U)`$ as well.
   - Part 4's identity
     $`c_c(T-T')=-\partial(c_cH)-c_{\lambda_2}H_1-c_{\lambda_1}H_2`$ is an
     identity of compact chains.

   So, for $`f`$ holomorphic only near the segment, each corner
   rectangle is, locally, $`c_c`$ times example 36's tube (the fold
   counted once), plus compact chains with one factor $`c_\lambda`$, plus a
   boundary.

*Proof.*
1. *Near end.* By Lemma T1 and Proposition T′,
   $`L=\log(-1/x)-\log(1-\beta)-\log(1+y)+\log r`$ with
   $`r=1-\beta+\alpha(1+\beta/T)+\rho/T-(c/T)\,s`$,
   $`\alpha=y(x+\beta(1-x))`$ and $`\rho=\beta(1-\beta)(1-x)y`$.
   - Write $`r=(1-\beta)(1+q)`$. Then $`\Delta=-\log(1+y)+\log(1+q)`$.
   - $`|x|=1`$ and $`|1-x|\le2`$ give $`|\alpha|\le R_y(1+2R_\beta)`$,
     $`|\rho|\le\bar\rho`$ and, for $`|s|\le\sqrt{\bar\rho}`$,
     $`|q|\le\bar q`$.
   - $`|\log(1+w)|\le-\log(1-|w|)`$ for $`|w|<1`$, on the principal branch.
     That is the branch continued from $`\Delta=0`$ on $`y=0`$, because the
     set of parameters is connected and $`1+q`$, $`1+y`$ stay in the disc
     of radius 1 about 1.
   - On $`y=0`$, $`\alpha=\rho=0`$, so $`q=0`$ and $`\Delta=0`$.

   *Corner 1.* By Proposition T″, $`\Delta=\log N-\log(1+bY)`$, with
   $`N-1=(1+1/T)A-(c/T)s+b(P-A)/T`$, $`|A|\le R_Y(1+2R_b)`$ and
   $`|P|\le\bar p_1`$. On $`Y=0`$, $`A=P=0`$.

   *Corner 2.* By Proposition T″, $`\Delta=\log Q`$ with
   $`Q=-W(T+1-b)/(x_{01}^2T)`$. Here:
   - $`\rho/b^2=k^2+2ks+P_2`$ and $`\kappa/b=k+s`$;
   - $`\alpha/b=(-T-b\rho/b^2+c\kappa/b)/(T+1-b)+Y`$;
   - $`W=(1-b)\alpha/b+b\rho/b^2`$ and $`x_{01}^2=-bW-(1-b)`$.

   The steps are:
   - On $`Y=0`$, $`ck=2T`$ gives $`\alpha/b=W=W_0=T/(T+1)`$ and
     $`x_{01}^2=x_{01,0}^2=-(T+1-b)/(T+1)`$. So $`Q=1`$.
   - The changes from these values are bounded by $`d_r`$, $`d_a`$,
     $`d_W`$ and $`R_bd_W`$, in turn.
   - $`Q=(1+\omega)/(1+v)`$, with $`\omega=(W-W_0)/W_0`$ and
     $`v=-b(W-W_0)/x_{01,0}^2`$. This gives $`|Q-1|\le\bar q_2`$.

   Only $`|s|`$ enters, so the bounds hold for complex $`s`$.
2. *Holomorphy, then the identity.* By part 1 and compactness, a
   neighbourhood of the closed polydisc in $`(\beta,y,s)`$ (or $`(b,Y,s)`$),
   with $`x`$ on $`\ell`$, is mapped into $`U`$. So the integrand of T′
   (T″) before the angle is averaged is holomorphic there.
   - Its even part in $`s`$ is a holomorphic function $`h`$ of
     $`(\beta,y,x,s^2)`$, and the average over the angle is
     $`\int h(\beta,y,x,\rho\cos^2\vartheta)`$.
   - That average is holomorphic in $`(\beta,y)`$ (or $`(b,Y)`$) on the
     closed bidisc.
   - Lemma T2 in each variable gives
     $`(0,R]=c_\lambda(S_R-\partial D_R)`$ with
     $`\partial S_R=c_\lambda^{-1}[R]`$. Multiplying out gives the identity
     of part 2. The face $`\partial\ell`$ lies in $`\sigma=0`$, at infinity
     by Lemma P.
   - At $`\eta=0`$ the two residues are at $`\beta=y=0`$ (or $`b=Y=0`$),
     where $`L=i\varphi`$ and the units are 1.
3. Parts 4 to 6 use $`f`$ only through the values of $`L`$ along H1 and
   H2. $`\blacksquare`$

*What it does not cover.*
- *The closed chain $`\tilde A_c`$.* Lemma T3's part 3 and its conclusion
  are about the closed chain $`\tilde A_c`$, which contains:
  - Theorem T's tails $`\tau_\beta`$ and $`\tau_y`$;
  - the chains with one circle listed after Proposition A″.

  On those tails $`|\operatorname{Re}L|`$ is unbounded. On the contour,
  the keyhole chain and $`\tilde R`$, $`|\operatorname{Im}L|`$ reaches
  about $`2\pi`$ (section 12 of CUSP_LOCAL_MODEL needs $`W>2\pi`$). So for
  a weight holomorphic only near the segment, the periods of these
  chains and the global integral are not defined, and no global statement
  is made. This is the same scope as at $`\eta=0`$.
- *Theorem T's model integrand.* There
  $`\Delta=-\log(1-\beta)-\log(1+y)`$, which does not vanish on $`y=0`$.
  With $`-\log(1-R_\beta)-\log(1-R_y)`$ in place of $`\bar\Delta`$ the
  same argument applies to it.
- An explicit $`R_0`$, which the conclusion does not need (Lemma T3, part 6).

*Which weights need it.* The physical weights are holomorphic on a strip,
so Lemma T3 already covers them:
- polynomials in $`\log z`$;
- $`\bar F^{(0)}`$ and $`\bar F^{(1)}`$, polynomials in $`L`$;
- $`\bar F^{(2)}`$, holomorphic on $`|\operatorname{Im}L|<3\pi`$
  (GATE_6_BOUNDS, section 2);
- the three-loop weight (THREE_LOOP_WEIGHT, "Corollary (the strip)");
- $`z^p`$ for $`|\operatorname{Re}p|<1-\eta`$, the growth condition that
  Theorem T's tails need.

Lemma T4's compact identity also holds for $`z^p`$ at every $`p`$, and
for weights with poles or branch points inside the strip, away from the
segment. With $`U`$ the strip $`|\operatorname{Im}L|<\pi+\delta_1`$, part 1
gives explicit radii for the compact identity of Proposition T″:
$`\bar\Delta<\delta_1`$.

*Checks* (`twisted_cycle.bidisc_excursion_bound` and
`twisted_cycle.bidisc_excursion`; criteria fixed before the run).
- *The bound.*
  - Settings: $`T=0.6`$, $`1.7`$ and $`5.59`$; at the near end
    $`(R_\beta,R_y)=(0.05,0.05)`$ and $`(0.05,10^{-3})`$; at the corners
    $`R_b=0.1`$ with $`R_Y=0.002`$ and $`2\times10^{-4}`$.
  - Samples: 49 points of each closed disc, 400 loop points clustered at
    the caps, and 13 angles.
  - The largest $`|\Delta|`$ is 0.65 to 0.99 of the bound in all 18
    cases.
  - $`\Delta=0`$ on the edge divisor, to $`6\times10^{-16}`$.
- *The $`\sqrt{R_Y}`$ law.* From $`R_Y`$ (or $`R_y`$) $`=10^{-4}`$ to
  $`10^{-6}`$ at $`T=1.7`$, the largest $`|\Delta|`$ falls by 10.25, 10.12
  and 10.12 at the three ends (pre-set interval $`[9,11]`$).
- *The identity.*
  - Five weights, none holomorphic on a strip:
    - poles at $`0.6+2i`$ and at $`0.35+i`$;
    - $`e^{0.3L}/(L+0.7+2.5i)`$;
    - $`\log(0.6-L)`$ and $`(L+0.6-i)^{1/3}`$, on principal branches,
      with cuts pointing away from the segment.
  - Settings: $`\eta=0.3`$ and $`0.1`$; $`T=0.6`$ and $`1.7`$; all three
    ends; near end $`R=0.05`$, corners $`R_b=0.1`$, $`R_Y=0.002`$.
  - In 56 cases rectangle and $`c_c`$ times torus agree to
    $`1.8\times10^{-15}`$ (pre-set $`10^{-10}`$).
  - Four cases were skipped, as the criteria require, because the bound
    exceeded the pole's distance 0.35 ($`T=0.6`$, near end and corner 2).
- *At $`\eta=0`$*, the torus over $`(2\pi i)^3`$ against $`M[F]`$ (pre-set
  $`10^{-10}`$).
  - Three weights pass at all three ends, to $`5.6\times10^{-11}`$ or
    better.
  - *Failed* for the pole at $`0.6+2i`$: $`1.3\times10^{-10}`$ at the near
    end and $`6.3\times10^{-9}`$ at the corners.
  - A diagnostic traced this to the loop's quadrature (its expectation
    was written before it ran):
    - the same $`\varphi`$ nodes applied to $`f(i\varphi)`$ alone miss by
      $`1.27\times10^{-10}`$ and $`6.25\times10^{-9}`$;
    - with twice as many nodes the torus agrees to $`3\times10^{-14}`$.
  - The compact identity holds node by node in $`\varphi`$, so it does not
    see this.
- *Controls* ($`T=1.7`$, $`\eta=0.3`$): the pole at distance 0.35, at
  radii where the largest $`|\Delta|`$ is 0.67 to 1.3.
  - At the near end the identity fails by 0.21, and stays at 0.21 when all
    quadrature orders are doubled.
  - At the corners it misses by $`3.0`$ and $`3.1\times10^{-2}`$, but by
    $`4.6`$ and $`5.1\times10^{-2}`$ at doubled orders. The size is not
    converged, because the pole then lies on the chain. By the pre-set
    rule these two controls are *inconclusive*.
  - At $`\eta=0`$ the same three miss the mean by 0.089, 0.089 and 0.21.
- *Internal review* (independent code, criteria fixed before each run).
  - It re-derived the three bounds by hand.
  - In 90 cases the largest $`|\Delta|`$ is at most 0.9985 of the bound,
    for real and complex $`s`$:
    - $`T`$ from 0.3 to 10;
    - first radius up to 0.9;
    - second radius where the inner quantity is 0.5 or 0.9;
    - a grid, then Nelder–Mead.
  - $`\Delta`$ computed from the invariants of explicit Minkowski vectors
    agrees with the code: at 40 digits, to $`4\times10^{-16}`$.
  - With its own integrand and quadrature:
    - the compact identity holds;
    - the torus at $`\eta=0`$ equals the mean to $`1.1\times10^{-12}`$;
    - the Apollonius curve gives the torus to $`6.5\times10^{-14}`$.
  - *Its own failed criteria, kept:*
    - its divisor test could not be evaluated in its implementation
      (0/0);
    - float rounding at corner 2 missed a tolerance of $`10^{-11}`$, at
      $`1.7\times10^{-11}`$ and $`1.2\times10^{-10}`$;
    - 15 of 90 identity cases did not converge at corner 2,
      $`\eta=0.1`$. That is its quadrature: with T″'s formulas the same
      cases agree to $`2.6\times10^{-15}`$;
    - its corner controls were placed where they could not fail;
    - one run had a bug in its integrand.
- *Record.*
  - The draft, reviewed internally, had four errors:
    - It stated part 2 for Theorem T's model integrand, which part 1
      does not bound. Counterexample, at $`R_\beta=0.05`$,
      $`R_y=10^{-3}`$, $`T=1.7`$, with a pole at $`0.04+i`$: Theorem T's
      identity fails by 0.16, while T′'s holds to $`2\times10^{-12}`$.
    - It claimed Lemma T3's conclusion for the closed chain
      $`\tilde A_c`$, whose tails leave the segment.
    - It said the leading term at the corners does not depend on $`R_b`$.
    - It left out the radius hypotheses: the proposed code returned
      negative bounds for radii above 1.
  - The first run was stopped by hand before its controls. Their doubled
    orders would have needed about 40 GB at the near end. The rerun sums
    the grid row by row, with the criteria unchanged.

**Theorem A (attachment in the model).** Let $`0<\psi<\pi`$ and let
$`\Lambda_\psi`$ be the Lorentzian chain of the model with the
prescription realised as in CUSP_LOCAL_MODEL section 8: $`\alpha`$ and
$`\beta`$ real, $`\rho`$ on the ray $`e^{i\psi}(0,\infty)`$. Let
$`0<R<1`$ and $`f`$ as in Theorem T and in the cited theorem, with in
addition $`|f(L)|\le A\,e^{\sigma_+\operatorname{Re}L}`$ for
$`\operatorname{Re}L\ge0`$, where $`\sigma_+<\eta`$. (Polynomially
bounded weights qualify; $`z^p`$ does only for
$`\eta-1<\operatorname{Re}p<\eta`$.) Then:

1. On the slab $`0<\beta<R`$, and on $`-R<\beta<0`$, the integral of
   $`\Omega_\eta`$ over $`\Lambda_\psi`$ converges absolutely.
2. $`\Lambda_\psi\cap\{0<\beta<R\}`$ is homologous to
   $`\Psi\big((0,R)\times(0,\infty)\times\ell\big)`$: their difference is
   the boundary of the chain swept by the deformations of the cited
   proof at each fixed $`\beta`$, up to faces on $`\beta=0`$ and
   $`\beta=R`$, on which the form restricts to zero.
3. $`\Lambda_\psi\cap\{-R<\beta<0\}`$ is a boundary up to such faces.
4. Hence the part of the Lorentzian chain in the slab $`|\beta|<R`$
   through the cusp is homologous to the regularised local chain plus a
   chain with one circle:

```math
\int_{\Lambda_\psi\cap\{|\beta|<R\}}\Omega_\eta=\frac{P_\eta}{(e^{2\pi i\eta}-1)^2}+\frac{E^\beta_\eta}{e^{2\pi i\eta}-1},
```

   with $`P_\eta`$ the period of the torus $`S_R\times S_R\times\ell`$ and
   $`E^\beta_\eta`$, over $`S_R\times(R,\infty)\times\ell`$, analytic at
   $`\eta=0`$: the remaining piece contributes at most a single pole.

*Proof.* (1) With $`\rho=\beta c\,e^{i\psi}`$ the modulus of the form is
$`\beta^{\eta-1}c^\eta\,d\beta\,dc\,d\alpha`$ over
$`|\alpha+ce^{i\psi}|\,|\alpha+1+ce^{i\psi}|\,|\alpha(1-\beta)-\beta ce^{i\psi}|`$
times $`|f|`$. For bounded $`f`$ the $`\alpha`$ integral is at most
$`C\,(1+\log(1/\beta)+\log^+(1/c))/(c(1+c))`$, the $`c`$ integral
converges at both ends, and what is left is
$`\beta^{\eta-1}(1+\log(1/\beta))`$, integrable on $`(0,R)`$. The growth
of $`f`$ enters in two places. Where $`|\alpha|\lesssim\beta c`$ the
cross-ratio is of order $`1/(\beta(1+c))`$, so a weight growing like
$`|z|^{\sigma_+}`$ leaves $`\beta^{\eta-1-\sigma_+}`$: this is why
$`\sigma_+<\eta`$ is needed. For large $`c`$ the cross-ratio is small,
of order $`1/c`$ where $`|\alpha|\sim c`$, so a weight growing like
$`|z|^{-\sigma}`$ costs $`c^{\sigma}`$, and the $`c`$ integral converges
because $`\sigma<1-\eta`$. For $`\beta<0`$ the same bounds hold. (2) At
fixed
$`\beta\in(0,R)`$ the cited proof closes the $`\alpha`$ contour around
the cut from the zero of $`x_{03}^2`$ (the other two zeros are in the
lower half plane), rescales, rotates the $`\rho`$ ray at fixed
$`u_3/\rho`$ without crossing $`y=-1`$, and moves the $`x`$ contour to
the unit circle. Each step sweeps a chain in the two-dimensional slice
on which the form is closed and, by the bounds of that proof,
integrable; their union over $`\beta\in(0,R)`$ is a chain whose boundary
is the difference of the two chains and faces at constant $`\beta`$,
where $`d\beta`$ vanishes. For $`\psi>\pi/2`$ the keyhole has to be small
enough not to reach the zero of $`u_1`$: in the rescaled variable its
radius $`r_0`$ must satisfy $`\beta r_0<\sin\psi`$. (3) For $`\beta<0`$ all three zeros are in
the upper half plane and the $`\alpha`$ contour closes in the lower one.
(4) From (2), (3) and Theorem T with $`(0,R)\times(0,\infty)`$ in place
of $`(0,1)\times(0,\infty)`$. $`\blacksquare`$

Without the condition $`\sigma_+<\eta`$ part 1 is false. For $`z^p`$
with $`p>0`$ the density of the modulus in $`\beta`$ behaves like
$`\beta^{\eta-1-p}`$ (`twisted_cycle.lorentzian_modulus_density` at
$`\eta=0.3`$, $`\psi=1`$: exponent $`-0.92`$ for $`p=0.2`$, still
integrable, and $`-1.20`$ for $`p=0.5`$, not). For
$`\operatorname{Re}p\ge\eta`$ the displayed formula survives only as an
iterated integral.

For bounded $`f`$ the modulus of $`\Omega_\eta`$ is integrable over all
of $`\Lambda_\psi`$, not only over the slab (numerically at
$`\eta=0.3`$, $`\psi=1`$: the density in $`\beta`$ is bounded at
$`\beta=1`$ and falls like $`|\beta|^{\eta-2}`$ at infinity). So the slab
is a choice: it is the neighbourhood of the cusp in which both chains
have $`\beta`$ as a real coordinate. The statement over $`0<\beta<1`$ is
not written out.

**Proposition A′ (an edge piece of the full integral against its three
corners).** Let both diagonals be spacelike and let $`A(p;T)`$ be the
edge piece of CUSP_LOCAL_MODEL section 11 for $`z^p`$, with $`p`$ and
$`\eta`$ as in the theorem "edge piece" there. Let
$`P^{\rm near}_\eta`$, $`P^{{\rm far},1}_\eta`$, $`P^{{\rm far},2}_\eta`$
be the torus periods of Propositions T′ and T″, and
$`\kappa_\eta=-\pi^{1+\eta}/\Gamma(1+\eta)`$ (the prefactor $`s`$ and the
measure of the transverse space). Then

```math
A(p;T)=\kappa_\eta\Big[\frac{P^{\rm near}_\eta}{(e^{2\pi i\eta}-1)^2}+\frac{P^{{\rm far},1}_\eta+P^{{\rm far},2}_\eta}{(e^{4\pi i\eta}-1)(e^{2\pi i\eta}-1)}\Big]+O\Big(\frac1\eta\Big).
```

*Proof.* By the cited theorem $`A=A_{\rm near}+A_{\rm far}+O(1/\eta)`$, and
each of the two terms is $`-2\pi^2i\,\frac{\sin\pi p}{\pi p}\,\eta^{-2}+O(1/\eta)`$.
The three torus periods are analytic in $`\eta`$ and equal
$`(2\pi i)^3\sin\pi p/(\pi p)`$ at $`\eta=0`$, so the first term in the
bracket is $`2\pi i\,\frac{\sin\pi p}{\pi p}\,\eta^{-2}+O(1/\eta)`$ and
the second is the same. $`\blacksquare`$

This is a statement about integrals, and its remainder comes from the
edge-piece theorem; it is not a second derivation of the coefficient.
What it adds is the identification, to leading order, of the two
leading terms with the three compact chains. Numerically
(`edge_piece_against_corners`; at the near end $`R=0.05`$ in the first
case and $`R=0.03`$ in the second; $`R_b=0.1`$, $`R_Y=0.02`$ at the far
end), with the edge piece from the cube integral of section 11:

| $`p,\ T`$ | $`\eta`$ | $`\eta^2A`$ | $`\eta^2\kappa[\dots]`$ | $`\eta\,(A-\kappa[\dots])`$ |
| --- | --- | --- | --- | --- |
| $`0.2,\ 1.7`$ | 0.2 | $`-50.62i`$ | $`-13.16i`$ | $`-187.3i`$ |
| | 0.1 | $`-44.23i`$ | $`-22.14i`$ | $`-220.9i`$ |
| | 0.05 | $`-40.70i`$ | $`-28.63i`$ | $`-241.4i`$ |
| | 0.02 | $`-38.47i`$ | $`-33.37i`$ | $`-255.0i`$ |
| $`0,\ 0.6`$ | 0.2 | $`-49.93i`$ | $`-11.69i`$ | $`-191.2i`$ |
| | 0.1 | $`-45.44i`$ | $`-21.63i`$ | $`-238.1i`$ |
| | 0.05 | $`-42.66i`$ | $`-29.28i`$ | $`-267.6i`$ |
| | 0.02 | $`-40.80i`$ | $`-35.05i`$ | $`-287.7i`$ |

The last column converges: the difference is a single pole. With the
one-dimensional form of the edge piece (`one_dimensional=True`) the
first case continues to $`-259.7i`$, $`-262.2i`$, $`-263.6i`$ at
$`\eta=0.01,0.005,0.002`$, and the second to $`-294.8i`$ and $`-300.6i`$
at $`\eta=0.01`$ and $`0.002`$. The limit depends on the radii, as the
coefficient of a single pole must. With one far corner left out the
column would grow like $`1/\eta`$. The two far corners weigh the same
to one per cent.

**Proposition A″ (the keyhole chain in a tube around the edge, full
integrand).** Keep the full integrand, with both diagonals spacelike.
Fix $`0<\beta<1`$ and a radius $`R_y`$ with $`\delta_\beta(R_y)<1`$, where

```math
\delta_\beta(R_y)=\frac{R_y(1+2\beta)(1+\beta/T)+2\beta(1-\beta)R_y/T+(c/T)\sqrt{2\beta(1-\beta)R_y}}{1-\beta}
```

(`twisted_cycle.tube_bound`) bounds $`|x_{04}^2/(t(1-\beta))-1|`$ on
$`|y|\le R_y`$, $`|x|\le1`$ and every transverse angle. Let $`f`$ have
the growth of Theorem T and be holomorphic on
$`|\operatorname{Im}L|<\pi+\arcsin R_y+\arcsin\delta_\beta(R_y)+\delta_0`$.
For part 1 let it also be holomorphic on
$`|\operatorname{Im}L|<2\pi+\delta`$, as the "two edges" theorem
requires: on the real line $`\operatorname{Im}L=2\pi`$ between the zero
of $`x_{01}^2`$ and the next zero. Let $`H`$ be a loop in the closed unit
disc of $`x`$ cut along $`(0,1)`$, lips allowed, from 1 around 0 back to
1 in the direction of $`\ell`$; the keyhole around the segment
$`(0,1)`$ is one. Then:

1. For $`0<\rho<2\beta(1-\beta)R_y`$ the integral over real $`\alpha`$ at
   fixed $`\beta`$, $`\rho`$ and transverse angle equals the integral
   over $`H`$, with $`x=u_3/(u_3+\rho/\beta)`$ and $`\rho`$ kept real.
   (The real line of $`\alpha`$ is $`H`$ run counterclockwise; the
   Jacobian of Lemma T1 is negative, so in the reduced form $`H`$ runs
   clockwise, like $`\ell`$.)
2. Let $`K_\beta^<`$ be the part of that chain with $`|y|<R_y`$: $`x`$
   on $`H`$ and $`y`$ on the ray of argument $`-\arg(1-x)`$ (because
   $`\rho=\beta(1-\beta)(1-x)y`$ is real), $`|y|<R_y`$. For the reduced
   form at fixed $`\beta`$, averaged over the transverse angle,

```math
\int_{K_\beta^<}=\int_{(0,R_y)\times\ell}+\int_{B_\beta},\qquad
B_\beta=\{x\in H,\ |y|=R_y,\ \arg y\ \text{from}\ 0\ \text{to}\ -\arg(1-x)\}.
```

3. The same holds along the edge $`(3,4)`$, in the coordinates
   $`(b,Y,x)`$ of Proposition T″, which are exact for $`0<b<T+1`$: at
   any fixed $`0<b<1`$, with $`R_Y`$ such that $`\delta'_b(R_Y)<1`$,
   where $`\delta'_b`$ (`twisted_cycle.tube_bound_far`) bounds the
   relative variation of $`W`$ and of $`x_{01}^2`$ on $`|Y|\le R_Y`$,
   $`|x|\le1`$, and with $`f`$ holomorphic on
   $`|\operatorname{Im}L|<\pi+2\arcsin\delta'_b(R_Y)+\delta_0`$. For small
   $`b`$ this is the second far corner.

*Proof.* (1) The "two edges" theorem of CUSP_LOCAL_MODEL section 9 puts
the $`\alpha`$ contour on a keyhole around the cut from the zero of
$`x_{03}^2`$, which is $`x=0`$; $`\alpha=\infty`$ is $`x=1`$, and the
upper half plane of $`\alpha`$ is that of $`x`$. The zeros of
$`x_{02}^2`$ and $`x_{01}^2`$ are at $`x=\infty`$ and at a real
$`x>1`$. Since $`\delta_\beta(R_y)<1`$, the zero $`\alpha_4`$ of
$`x_{04}^2`$ satisfies $`\alpha_4<-R_y(1+2\beta)`$, hence
$`x/(1-x)<-\tfrac12`$ there, which is outside the closed unit disc. The
integrand vanishes like $`(1-x)^2`$ at $`x=1`$. So the keyhole can be
moved to any such $`H`$. (2) Two uses of Cauchy's theorem. At fixed
$`x`$ on $`H`$ the form is $`y^{\eta-1}`$ times a function holomorphic
in $`y`$ on $`|y|\le R_y`$: the far propagator does not vanish, and
after the average over the transverse angle only even powers of
$`\sqrt\rho\cos\vartheta`$ remain. It is integrable at 0, and
$`|\arg(1-x)|<\pi/2`$, so the ray is the segment $`(0,R_y)`$ plus the
arc. At fixed $`y`$ in $`(0,R_y)`$ the form is holomorphic in $`x`$ on
the unit disc cut along $`(0,1)`$ and of order $`|1-x|^\eta`$ at
$`x=1`$, and $`H`$ and $`\ell`$ both run from 1 to 1 around 0, so $`H`$
can be moved to $`\ell`$. (3) At fixed $`b`$ and fixed real transverse
position, $`x=(\alpha-\alpha_3)/(\alpha-\alpha_4)`$, with
$`\alpha_3=\rho/b`$ the zero of $`x_{03}^2`$ and
$`\alpha_3-\alpha_4=(T+1)|v-v_*|^2/(b\,(T+1-b))>0`$. So the upper half
plane of $`\alpha`$ is that of $`x`$, $`\alpha=\infty`$ is $`x=1`$, the
zero of $`x_{03}^2`$ is $`x=0`$ and that of $`x_{04}^2`$ is
$`x=\infty`$. For small $`R_Y`$ the zeros of $`x_{01}^2`$ and
$`x_{02}^2`$ are negative and $`\alpha_4`$ is positive, so they lie to
the left of $`\alpha_4`$, at real $`x>1`$. The closed unit disc is the
half plane to the right of the midpoint of $`\alpha_4`$ and
$`\alpha_3`$, so the keyhole around the zero of $`x_{03}^2`$ can be
moved to $`H`$ as in (1), and $`|v-v_*|^2`$ real puts $`Y`$ on the ray
of argument $`-\arg(1-x)`$. Then the two steps of (2) with the form of
Proposition T″, whose factors $`W`$ and $`x_{01}^2`$ are holomorphic
and non-zero on $`|Y|\le R_Y`$, $`|x|\le1`$ for real transverse angle.
$`\blacksquare`$

Integrating over the position along the edge. The hypotheses are: at
the near corner the bound $`\delta<1`$ of Proposition T′ on
$`|\beta|\le R`$, $`|y|\le R_y`$, so that the far propagator stays away
from zero for complex $`\beta`$ as well, and $`f`$ holomorphic on
$`|\operatorname{Im}L|<\pi+\arcsin R+\arcsin R_y+\arcsin\delta+\delta_0`$;
in the middle a radius $`R_y(\beta)`$ with $`\delta_\beta(R_y(\beta))<1`$
on $`[R,1-R_b]`$; at the first far corner $`R_Y`$ so small that
$`\delta_{1-b}(bR_Y)<1`$ for $`0<b\le R_b`$ (at $`T=1`$, $`R_Y=0.05`$ is
too large); along the edge $`(3,4)`$ the bound $`\delta'`$.

| Where | Product part | Arcs |
| --- | --- | --- |
| Near corner, $`0<\beta<R`$, $`R_y`$ fixed | the square of Proposition T′: its torus over $`(e^{2\pi i\eta}-1)^2`$ | $`(0,R)\times B`$ with $`B`$ independent of $`\beta`$ and the form $`\beta^{\eta-1}`$ times a function holomorphic in $`\vert\beta\vert\le R`$: one circle, over $`e^{2\pi i\eta}-1`$ |
| Middle of the edge $`(2,3)`$, $`R\le\beta\le1-R_b`$ | one circle in $`y`$, over $`e^{2\pi i\eta}-1`$ | no circle, no pole |
| First far corner, $`R_y=bR_Y`$ | the rectangle of Proposition T″: its torus over $`(e^{4\pi i\eta}-1)(e^{2\pi i\eta}-1)`$ | one circle in $`b`$, over $`e^{4\pi i\eta}-1`$ |
| Second far corner, $`0<b<R_b`$ | the same | the same |
| Edge $`(3,4)`$ beyond its corner, $`R_b\le b<1`$ | one circle in $`Y`$, over $`e^{2\pi i\eta}-1`$ | no circle, no pole |

So, for the reduced form with the transverse angle integrated, the part
of the keyhole chain inside the tubes around the edges $`(2,3)`$ and
$`(3,4)`$ is homologous to the three regularised local chains plus
chains with one circle or none. This is a statement about chains, and
its proof is elementary. (At a fixed transverse angle Lemma T2 does not
apply: the form is then holomorphic in $`\sqrt\beta`$ and $`\sqrt y`$
only.) With Proposition A′ the integral over the rest of the keyhole
chain is $`O(1/\eta)`$ as $`\eta\to0^+`$, for powers under the
hypotheses of the edge-piece theorem and for the benchmark weights by
the superposition of CUSP_LOCAL_MODEL section 12: the edge piece minus
the integral over the tube part, which converges absolutely, is the
iterated integral over the rest. That part is a statement about the
integral.

Numerically, with $`H`$ the circle through 1 with centre 0.3, at
$`T=1.7`$, $`\eta=0.3`$ and the weights 1, $`\log^2z+\pi^2`$,
$`z^{0.2}`$:

- Part 1 (`twisted_cycle.slice_integrals`): the integral over the real
  line, turned by 45 degrees about a point between the zeros, against
  the loop, at $`(\beta,\rho)=(0.5,\,0.003)`$, $`(0.03,\,5\times10^{-4})`$,
  $`(0.95,\,2\times10^{-5})`$: they agree to $`2\times10^{-10}`$.
- Parts 2 and 3 (`twisted_cycle.keyhole_tube`): the two sides agree to
  $`2\times10^{-14}`$ of their size at $`\beta=0.03`$ ($`R_y=0.05`$),
  $`0.5`$ ($`0.02`$), $`0.95`$ ($`0.001`$) and on the edge $`(3,4)`$ at
  $`b=0.05`$, $`0.6`$, $`0.95`$ ($`R_Y=0.02`$); the arcs are 2 to 10 per
  cent of the total.
- The strip is needed: with a pole of $`f`$ at $`L=i(\pi+0.02)`$ the
  identity fails by 2 per cent at $`\beta=0.5`$, $`R_y=0.02`$, and with
  the pole at $`i(\pi+0.04)`$ it holds.
- The keyhole term against the position-space integrand
  $`\rho^\eta\,t\,f(L)/\prod x_{0i}^2`$ on the same chain: $`10^{-6}`$,
  the accuracy of that quadrature.

**The timelike piece that works.** Let $`s=-1`$ and $`t=T>1`$, and take
the edge $`(2,3)`$ piece of CUSP_LOCAL_MODEL section 14: the keyhole
around the zero of $`x_{03}^2`$ with its cut along $`u_3>0`$. There
$`x_{04}^2=T(1-\beta)+\alpha(T-\beta)-\rho+c'\kappa`$ with
$`c'=2\sqrt{T(T-1)}`$, which is the spacelike expression with $`T`$
replaced by $`-T`$, and in the resolved coordinates $`z`$ is again
$`-r/((1-\beta)(1+y)x)`$ with $`r=x_{04}^2/t`$. Proposition A″ holds for
this piece with three changes. (i) The bound $`\delta_\beta`$ has
$`|1-\beta/T|`$, $`1/T`$ and $`c'/T`$ in place of $`1+\beta/T`$, $`1/T`$
and $`c/T`$; and part 1 uses in addition the sufficient condition
$`2R_y+(c'/T)\sqrt{2\beta R_y/(1-\beta)}<1`$ (what is needed is that
$`\alpha_4`$ lies to the left of the midpoint of $`\alpha_w`$ and
$`\alpha_3`$). Both zeros of $`x_{03}^2`$ and $`x_{04}^2`$ now lie in the
upper half plane of $`\alpha`$, and the condition gives
$`\alpha_4<\alpha_w`$, so the zero of $`x_{04}^2`$ is at a real
$`x>1`$, outside the closed disc, for $`0<\rho<2\beta(1-\beta)R_y`$.
Part 1 then holds for the keyhole $`K_3`$ around the zero of
$`x_{03}^2`$, which is the piece itself; the integral over real
$`\alpha`$ is here $`K_3+K_4`$ (CUSP_LOCAL_MODEL section 14, step 1). (ii) At the second far corner,
$`v_*=-bk'e`$ with $`k'=\sqrt{T/(T-1)}`$,
$`\alpha=\alpha_4+bY`$ and $`|v-v_*|^2=b^2(T-1+b)(1-x)Y/(T-1)`$ give
exactly $`x_{03}^2=b^2xY`$ and $`x_{04}^2=(T-1+b)\,bY`$. (iii) The cusp
$`x_4`$ is at $`\beta=T>1`$, so for $`0<b<1`$ this corner lies on the
prolongation of the edge $`(3,4)`$ beyond $`x_3`$, not on the edge. The
proofs are those of Proposition A″ with these substitutions: in the
coordinates of the second far corner the two zeros approach each other
from the same side, and $`x=(\alpha-\alpha_3)/(\alpha-\alpha_4)`$ still
maps the closed disc to the half plane to the right of their midpoint,
where $`\operatorname{Re}(\alpha-\alpha_4)>0`$ and the logarithm of
$`x_{04}^2`$ is continuous. On that prolongation the two zeros lie on
the same side, so the full integrand has no pinch there: the corner,
with its half unit, belongs to the split into $`K_3`$ and $`K_4`$ and
presumably is compensated in $`K_4`$. This is an inference, not
checked; the local form of $`K_4`$ at $`x_3`$ along the prolongation
would decide it.

Numerically (`keyhole_tube` with $`T=-2.2`$, $`\eta=0.3`$, the weights 1,
$`\log^2z+\pi^2`$, $`z^{0.2}`$): the identity holds to $`2\times10^{-14}`$
at $`\beta=0.03,0.5,0.95`$ and at $`b=0.05,0.5`$ along the prolongation;
the coordinates of (ii) are exact to $`10^{-15}`$; the bounds hold on
random points; and in the tube the zero of $`x_{04}^2`$ stays outside
the disc. So for this piece the attachment in the tubes is the same as
with spacelike diagonals. Its single pole as an integral is given by the
corollary of CUSP_LOCAL_MODEL section 11.5, which covers both signs of
$`\varrho`$.

The step from the real domain to the keyhole is a deformation of the
$`\alpha`$ contour in each slice, and it sweeps the whole upper half
plane of $`\alpha`$, not a neighbourhood of the cusp. So what is
attached to the local chain is not the real domain cut down to a
neighbourhood of the cusp, but the keyhole chain cut down to the tube.
The real domain with $`-i0`$ is not an absolutely convergent chain even
in the model (CUSP_LOCAL_MODEL section 8, where the order of integration
is part of the definition); the keyhole chain is what represents it
there. Step 3 of that proof shows it to be absolutely convergent at
each fixed $`\beta`$, and the bound is integrable over $`\beta`$ when
the loop is fixed in $`x`$. For the full integrand the absolute
convergence of the whole keyhole chain has not been checked.

**Lemma M (boundaries that move with the radial coordinate).** Let a
region be $`\{0<a<R\}\times\Omega(a)`$ with $`\Omega(a)=\phi_a(\Omega_0)`$
for real $`a`$, where $`\phi:\{|a|\le R\}\times\Omega_0\to`$ (complexified
fibre) is holomorphic in $`a`$ and $`C^1`$ in the fibre point, and let
the form be $`a^{s-1}G(a,\xi)\,da\,d\xi`$, where
$`G(a,\phi_a(\xi))\det D\phi_a(\xi)`$ is holomorphic in $`a`$ for each
$`\xi`$ and bounded by an integrable function of $`\xi`$ uniformly for
$`|a|\le R`$ (the fibres need not be compact). Then
$`H(a)=\int_{\Omega_0}\phi_a^*\big(G(a,\cdot)\,d\xi\big)`$ is holomorphic
on $`|a|\le R`$ and equals $`\int_{\Omega(a)}G(a,\cdot)\,d\xi`$ for real
$`a`$, so Lemma T2 applies to $`\int_0^Ra^{s-1}H(a)\,da`$.

*Proof.* Morera and Fubini; the change of variables for real $`a`$.
$`\blacksquare`$

The end of a lip at $`\alpha/b=A_3`$ is $`U=A_3-(1-b)P`$ in the
$`b`$-chart: take $`\phi_a`$ to move the end of the lip along the complex
$`U`$-plane; there $`\operatorname{Re}U\ge A_3-A_1-R_xA_1`$ stays away
from all zeros, so this case is of the stated form.

*The tube around the edge $`(3,4)`$ next to $`x_3`$.* In the $`b`$-chart
its boundary $`|Y_2|=R_Y`$, with $`Y_2=U-U_4(b;P,\vartheta)`$, moves with
$`b`$, and where it crosses the circle $`|U|=r_0(1+P)`$ the crossing is
not analytic at tangency. So near the direction of $`(3,4)`$ another
chart is used. Its base coordinates are $`(c,\vartheta')`$ with
$`c=(1-x)Y_2=(T+1)|v-v_*|^2/\big(b^2(T+1-b)\big)`$ and $`\vartheta'`$ the
angle of $`v-v_*`$, and its fibre is the loop $`H`$ in $`x`$ of
Proposition A″ (the keyhole at fixed base, with $`Y_2=c/(1-x)`$), cut at
$`|Y_2|=Y_{\max}`$, that is $`|1-x|=c/Y_{\max}`$, and joined there to the
two lips along that circle. For a weight that is not entire in $`L`$
(Proposition R′, part 2) $`H`$ is taken along the lips outside the tube
(the two lips of $`(0,1-c/Y_{\max})`$ closed by a small circle round
$`x=0`$), so that the excursion of $`\operatorname{Im}L`$ beyond $`\pm\pi`$
on the fibre comes from complex $`b`$ only; on the circle through 1 with
centre 0.3 it reaches about 1.3 where $`|Y_2|`$ nears $`Y_{\max}`$. In these coordinates the boundary of the
tube is $`|1-x|=c/R_Y`$, and $`H`$, the cut and the joining arcs are
the same for every $`b`$. Beyond the cut the lips run on to the end
$`\alpha/b=A_3`$ of the $`b`$-chart, $`Y_2=A_3+c-(1-b)P`$, which moves
with $`b`$ and is treated as the end of a lip above (Lemma M); this
needs $`Y_{\max}\le A_3-A_1`$, so that the end lies beyond the cut. For
complex $`b`$ the zero of $`x_{01}^2`$ is at $`Y_2=c-P-1/b`$, beyond the
end of the lips when $`R_x(A_3+A_1)`$ is small, as in part 2 (explicitly: Lemma Q′, item 2). The base points where the tube boundary
crosses $`H`$ form a fixed set, and the form is $`b^{2\eta-1}`$ times the
form of Proposition T″, holomorphic in $`b`$ for $`|b|\le R_x`$ when
$`R_xY_{\max}`$ is small. So Lemma T2 applies to this region directly,
and the tube part is that of Proposition A″, part 3, in the same
coordinates. The region is joined to the $`b`$-chart region along
$`c=c_1`$, with four conditions:

- $`c_1>2R_Y`$, so that for $`c\ge c_1`$ the whole of $`H`$ lies outside
  the tube;
- $`c_1<Y_{\max}`$, so that for $`c\le c_1`$ the cut circle
  $`|1-x|=c/Y_{\max}`$ meets the lips at $`x=1-c/Y_{\max}`$ in $`(0,1)`$
  and does not enclose $`x=0`$;
- $`(\sqrt{T/(T+1)}+\sqrt{c_1})^2<(1-R_x)A_1`$, so that the disc
  $`c\le c_1`$ lies in $`P<A_1`$;
- $`\sqrt{T/(T+1)}-\sqrt{c_1}>\sqrt{c_1/2+R_Y}`$, with a margin for
  $`|b|\le R_x`$, so that $`P>c/2+R_Y`$ on that disc. (Earlier versions gave
  the square of this inequality, which also holds when $`\sqrt{c_1}`$ is
  larger than about $`3.4\sqrt{T/(T+1)}`$. There the disc $`c\le c_1`$ contains
  $`P=0`$ and the claim fails; internal review 50 found an example. Every set
  of radii used in this repository has $`\sqrt{c_1}<\sqrt{T/(T+1)}`$.)

The closed unit disc of $`x`$ is $`\operatorname{Re}U\ge-c/2`$, with
$`U=cx/(1-x)`$. So the last condition keeps $`H`$ outside the tube around
$`(2,3)`$, and keeps the zero of $`x_{02}^2`$, at $`x=P/(P-c)`$, outside
the disc. It is sufficient because $`P\ge(k-\sqrt c)^2`$ and
$`(k-\sqrt c)^2-c/2`$ decreases in $`c`$ for $`\sqrt c<2k`$; at $`T=1.7`$ it holds for
$`c_1\le0.15`$. Without it the claim below fails: at $`c_1=0.3`$ the two
fibres differ (a review found $`+178.8i`$ against $`-143.1i`$ at one base
point). In the $`b`$-chart, with the scaled transverse
variable $`\tilde v`$ ($`|\tilde v|^2=P`$, $`v=b\sqrt\beta\,\tilde v`$),
that surface is the circle
$`|\sqrt\beta\,\tilde v-ke|^2=c_1(T+1-b)/(T+1)`$, $`k=\sqrt{T/(T+1)}`$,
which moves with $`b`$ by a translation and a scaling. Lemma M applies
with $`\phi_a`$ that affine map, cut off away from the interface, with
the radius of the keyhole circle carried along. On the interface no
tube boundary meets the fibre; the two fibres (this one, and the lips
with the circle $`|U|=r_0(1+P)`$) have the same end $`\alpha/b=A_3`$ and
no zero lies between them (that of $`x_{02}^2`$ is outside the unit disc
by the last condition, those of $`x_{01}^2`$ and $`x_{04}^2`$ are at real
$`x>1`$ and at $`x=\infty`$), so they give the same fibre integral by
Cauchy's theorem.

Numerically (`twisted_cycle.near_34_region`, $`\eta=0.3`$, $`T=1.7`$,
$`R_Y=0.02`$, a window of $`c`$ through the crossing): the segment and
the circle over $`e^{4\pi i\eta}-1`$ agree to $`10^{-15}`$ for
$`p=-0.3`$, $`0.2`$ and $`0.45`$, with the loop joined to the lips at
the cut (the lips beyond the cut, whose end moves with $`b`$, are not
included in that check; run 43 includes them, Lemma Q′, check 5). Where the whole loop lies outside the tube,
$`c>2(1-\text{centre})R_Y`$, two different loops $`H`$ give the same fibre
integral, and the integrand of this chart equals
the one computed from $`(\alpha,\beta,\rho,u_3)`$, at real and complex
$`b`$. A review confirmed the chart, the exponents of the table below
(numerically for six rows) and $`D_0`$ against the original integrand
($`2\times10^{-15}`$), and found the outer end of this region not joined
to the lips and the radius of the circle in part 3 uncapped; both are
corrected.

**Proposition R (the rest of the keyhole chain, one divisor at a
time).** Let both diagonals be spacelike and $`F=z^p`$ with
$`-1<p<0`$. Then the circle of the keyhole can be shrunk, the keyhole is
$`2i\sin\pi p`$ times an integral over its two lips
(CUSP_LOCAL_MODEL section 11.1), and in the coordinates of Lemma T1

```math
\int_K\Omega^{\rm red}_\eta=-2i\sin(\pi p)\,J,\qquad
J=\int_0^1\!d\beta\int_0^\infty\!dy\int_0^1\!dx\;\beta^{\eta-1}(1-\beta)^{\eta-p}\,y^{\eta-1}(1+y)^{-1-p}\,(1-x)^{\eta}\,x^{-1-p}\,\big\langle r^{\,p-1}\big\rangle_\vartheta ,
```

with $`r=x_{04}^2/t>0`$ and $`K`$ the keyhole chain of the edge piece,
so that $`A(p;T)=\kappa_\eta\int_K\Omega^{\rm red}_\eta`$. On the lips use
$`\beta`$, $`\rho`$ and $`u_3=x_{03}^2>0`$, and put $`\nu=\rho/\beta`$.

1. *Next to the prolongation of the edge $`(1,2)`$, outside the tube.*
   For small $`R`$, the region $`\beta<R`$, $`\nu<\nu_1`$,
   $`u_3+\nu\ge\tilde R`$ contributes
   $`\int_0^R\beta^{\eta-1}F_1(\beta)\,d\beta`$ and the region
   $`\nu\ge\nu_1`$, $`\rho<R\nu_1`$ contributes
   $`\int_0^{R\nu_1}\rho^{\eta-1}F_2(\rho)\,d\rho`$, with $`F_1`$ and
   $`F_2`$ holomorphic on the discs. By Lemma T2 each is a chain with one
   circle, over $`e^{2\pi i\eta}-1`$.
2. *Next to the cusp $`x_3`$, between the two tubes.* Put $`b=1-\beta`$
   and $`\tilde\rho=\rho/\beta`$. Three charts cover the chain next to
   $`x_3`$ outside the tubes. In the $`b`$- and $`\lambda`$-charts the
   radial coordinate is a function of the base point $`(\beta,\rho)`$,
   not of $`u_3`$, so the keyhole, circle included, is a fibre; the
   $`\alpha`$-chart contains lips only, where $`\alpha`$ is real. The cuts
   between the charts are fixed or move analytically with the radial
   coordinate. With $`A_1\ge1`$, $`A_3>\max(1,A_1)`$ and
   $`r_0(1+A_1)\le R_Y/5`$:

   | Chart | Radial | Fibre | Region |
   | --- | --- | --- | --- |
   | $`b`$ | $`b`$ | $`P=\tilde\rho/b^2`$, $`U=u_3/b^2`$, $`\vartheta`$ | $`P\le A_1`$, $`\alpha/b\le A_3`$ |
   | $`\lambda`$ | $`\lambda=\tilde\rho/b`$ | $`q=b^2/\tilde\rho`$, $`V=u_3/\tilde\rho`$, $`\vartheta`$ | $`P>A_1`$, $`\alpha/\lambda\le A_3`$ |
   | $`\alpha`$ | $`\alpha`$ | $`b''=b/\alpha`$, $`\tau=\tilde\rho/(\alpha b)`$, $`\vartheta`$ | $`\alpha<R_x`$; $`b''<1/A_3`$ where $`\tau\le A_1b''`$, $`\tau<1/A_3`$ where $`\tau>A_1b''`$ |

   In each the form is $`(\text{radial})^{2\eta-1}`$ times a function
   holomorphic in the radial coordinate on a disc. By Lemma T2 with the
   exponent $`2\eta`$ each region equals a chain with one circle, over
   $`e^{4\pi i\eta}-1`$; expanding the circle integral gives its pole
   and a part analytic at $`\eta=0`$.
3. *Everything else*, outside the tubes of Proposition A″ and the
   regions of parts 1 and 2, has an integrand dominated, uniformly for
   $`|\eta|\le\eta_0`$ when $`\operatorname{Re}p<1-\eta_0`$, by an
   integrable function given in the proof, so its integral is analytic
   at $`\eta=0`$.

Consequently $`J=j_{-2}/\eta^2+j_{-1}/\eta+O(1)`$ with
$`j_{-2}=2/|p|`$, from the corners with weights $`1,\tfrac12,\tfrac12`$,
and $`j_{-1}`$ a sum over the divisors the chain meets, each a finite
part at $`\eta=0`$ (with the radial coordinates $`\beta,y`$ at the near
corner, $`b,Y`$ at the first far corner and $`b,Y_2`$ at the second):

| Divisor | Density at $`\eta=0`$ | Finite part |
| --- | --- | --- |
| The three corners | | $`2\,\partial_\eta B(-p,1+\eta)\vert_0=2(\psi(1)-\psi(1-p))/\vert p\vert`$ |
| Prolongation of $`(1,2)`$ beyond $`x_2`$ | $`dy/(\vert p\vert\,y(1+y))`$, $`0<y<\infty`$ | 0 |
| Edge $`(2,3)`$ | $`d\beta/(\vert p\vert\,\beta(1-\beta))`$, $`0<\beta<1`$ | 0 |
| Edge $`(3,4)`$ from $`x_3`$ to $`\beta=0`$ | $`(T+1)\,db/(\vert p\vert\,b(T+1-b))`$, $`0<b<1`$ | $`\log((T+1)/T)/\vert p\vert`$ |
| Divisor over $`x_3`$, weight $`\tfrac12`$ | $`Y^{-1}x^{-1-p}\langle N_0^{\,p-1}\rangle\,dY\,dx`$ | $`-\log((T+1)/T)/\vert p\vert`$ (exact, below) |

Here $`N_0=1+(1+1/T)Y-(c/T)\sqrt{(1-x)Y}\cos\vartheta`$. The sum is
$`2(\psi(1)-\psi(1-p))/|p|`$, which is the single pole given by the
corollary of CUSP_LOCAL_MODEL section 11.5.

*Proof and its status.* (1) In the first region
$`x_{02}^2=-\beta(u_3+\nu)/(1-\beta)`$,
$`x_{01}^2=-\beta(u_3+\nu+1-\beta)/(1-\beta)`$ and $`\rho=\beta\nu`$, so
the integrand is $`\beta^{\eta-1}\nu^\eta`$ times a function of
$`\beta`$ in which, for $`|\beta|\le R`$, $`-x_{04}^2/T`$ differs from
$`1+u_3`$ by at most $`C(R+\sqrt{R\nu_1})(1+u_3)`$ and
$`\operatorname{Re}(u_3+\nu+1-\beta)\ge1-R`$, uniformly in $`u_3>0`$;
nothing vanishes, the transverse average leaves even powers of
$`\sqrt\beta`$, and the integrand decays like $`u_3^{-4}`$. In the
second, with $`n=\beta/\rho\le1/\nu_1`$,
$`x_{02}^2=-\rho(nu_3+1)/(1-\beta)`$,
$`x_{01}^2=-\rho(nu_3+1+n(1-\beta))/(1-\beta)`$ and $`\beta=n\rho`$, and
the integrand is $`\rho^{\eta-1}`$ times a function with the same
properties for $`|\rho|\le R\nu_1`$, except the decay: as $`n\to0`$ it is
only $`u_3^{-2}`$, and the bound uniform in $`n`$ is a constant times
$`u_3^{-1-\operatorname{Re}p}(1+u_3)^{\operatorname{Re}p-1}`$, still
integrable (internal reviews 48 and 50). The cut $`\nu=\nu_1`$ is a
coordinate surface in both charts, and $`u_3+\nu=\tilde R`$ is the
boundary of the tube of Proposition A″ taken with the radius
$`\tilde R/(1-\beta)`$, which varies holomorphically with $`\beta`$
(at the near corner of Proposition A″ the radius is fixed; the two
differ by a chain on which the form is holomorphic in $`\beta`$). The
charts need $`\nu_1\ge\tilde R`$, so that the second region does not
enter the tube, and $`R\nu_1`$ below $`T/(T+1)`$ by more than the width
of the tube around the edge $`(3,4)`$, which reaches $`\beta\to0`$ at
$`\rho\to T/(T+1)`$. This part is proved as written.

(2) *The three charts next to $`x_3`$.* With
$`\tilde\rho=\rho/\beta`$ the invariants are, exactly
(`twisted_cycle.near_x3_charts`):

| | $`b`$-chart | $`\lambda`$-chart | $`\alpha`$-chart |
| --- | --- | --- | --- |
| $`x_{03}^2`$ | $`b^2U`$ | $`q\lambda^2V`$ | $`b''\alpha^2(1-\tau(1-b''\alpha))`$ |
| $`x_{02}^2`$ | $`-b(1-b)(U+P)`$ | $`-\lambda(1-q\lambda)(V+1)`$ | $`-\alpha(1-b''\alpha)(1+\tau b''\alpha)`$ |
| $`x_{01}^2`$ | $`-(1-b)(1+b(U+P))`$ | $`-(1-q\lambda)(1+\lambda(V+1))`$ | $`-(1-b''\alpha)(1+\alpha(1+\tau b''\alpha))`$ |
| $`x_{04}^2/\text{radial}`$ at 0 | $`-\big(T+(T+1)(U+P)-c\sqrt P\cos\vartheta\big)`$ | $`-\big(Tq+(T+1)(V+1)-c\sqrt q\cos\vartheta\big)`$ | $`-\big(Tb''+T+1-c\sqrt{\tau b''}\cos\vartheta\big)`$ |
| Jacobian | $`b^3(1-b)`$ | $`q\lambda^3(1-q\lambda)`$ | $`b''\alpha^3(1-b''\alpha)`$ |

With $`\rho^\eta`$ and the four propagators, of degrees 0, 1, 2 and 1 in
the radial coordinate, the form is $`(\text{radial})^{2\eta-1}`$ times a
function of the radial coordinate and the fibre. That function is
holomorphic in the radial coordinate on a disc of radius $`R_x`$ as long
as no propagator vanishes there:

- $`x_{01}^2`$ is $`-1`$ up to $`O(R_x(1+A_1+1/A_1+A_3))`$ in all three
  charts (in the $`\lambda`$-chart $`q\lambda\le R_x/A_1`$).
- $`x_{02}^2`$ divided by the radial coordinate vanishes at $`U=-P`$,
  $`V=-1`$, resp. never. In the $`b`$-chart, $`U+P=y/b=Y`$ is the
  coordinate of Proposition T″ at the first far corner, so outside the
  tube around the edge $`(2,3)`$, $`|U+P|\ge R_Y`$; in the $`\lambda`$-
  chart $`V`$ is on the keyhole round 0, at distance about 1 from $`-1`$.
- $`x_{04}^2`$ divided by the radial coordinate vanishes at the radial
  coordinate 0 only where $`U=0`$ (resp. $`V=0`$) and the transverse
  position is $`v_*`$, which is the edge $`(3,4)`$. In the
  $`\alpha`$-chart the bracket is at least
  $`T+1+Tb''-c\sqrt{\tau b''}=(\sqrt{T+1}-\sqrt{\tau Tb''})^2+(1-\tau)Tb''`$;
  since $`\tau\le A_1b''<A_1/A_3`$ where $`P\le A_1`$ and $`\tau<1/A_3`$
  where $`P>A_1`$, it is bounded below when $`A_3>\max(1,A_1)`$. Outside
  the tube around $`(3,4)`$ the bracket is therefore bounded below, and
  it stays so for small complex radial values.
- $`x_{03}^2`$ is the keyhole variable. Where the circle of the keyhole
  meets the region outside the tubes it is taken as
  $`|u_3|=r_0(b^2+\tilde\rho)`$: $`|U|=r_0(1+P)`$ in the $`b`$-chart,
  $`|V|=r_0(1+q)`$ in the $`\lambda`$-chart, fixed in the fibre. With
  $`r_0(1+A_1)\le R_Y/5`$, a point of it outside the tube around
  $`(2,3)`$ has $`P\ge R_Y-r_0(1+P)`$, and one outside the tube around
  $`(3,4)`$ has $`|U_4|\ge R_Y-r_0(1+P)`$; there it stays within a
  quarter of the distance to $`U=-P`$ and $`U=U_4`$.
  - In the $`\lambda`$-chart $`V=-1`$ is at distance 1.
  - $`V_4=-c/P`$, with $`c`$ Lemma M's base coordinate. Lemma M's third
    condition gives $`c\ge4r_0(1+P)`$, so $`|V_4|\ge4|V|`$ on the circle,
    inside the tube or not (the proof of the quarter claim, in
    Proposition P′'s checks).
  - $`V_4`$ is not at a distance of about 1, as an earlier version said:
    its smallest modulus is 0.038, 0.031 and 0.026 at $`T=1.7`$, 4 and
    30.
  Where the circle lies inside a tube it can enclose these zeros, and
  there the loop is the $`H`$ of Proposition A″; the two differ by a
  chain on the tube boundary, as in part 1. The $`\alpha`$-chart
  contains no part of the circle: its lips have
  $`U=(1-\tau(1-b))/b''>A_3-A_1`$ where $`P\le A_1`$ and
  $`V=1/\tau-(1-b)>A_3-1`$ where $`P>A_1`$, against $`r_0(1+A_1)`$ and
  $`r_0(1+1/A_1)`$ on the circle.

The cuts: $`P=A_1`$ is $`q=1/A_1`$, fixed in both charts. $`\alpha/b=A_3`$
is $`b''=1/A_3`$ in the $`\alpha`$-chart and $`U=A_3-(1-b)P`$ in the
$`b`$-chart; $`\alpha/\lambda=A_3`$ is $`\tau=1/A_3`$ in the
$`\alpha`$-chart and $`V=A_3-1+q\lambda`$ in the $`\lambda`$-chart; both
lie on the lips, away from the circle, and move analytically (Lemma
M). The boundary of the tube around $`(2,3)`$ is $`|U+P|=R_Y`$, fixed;
that of the tube around $`(3,4)`$ moves, and is handled in the
coordinates of Proposition T″ (after Lemma M). The outer boundaries are where the
radial coordinate equals $`R_x`$; beyond them the chain belongs to part
3. With these definitions the three regions are disjoint and, since on
the lips $`\lambda\le\alpha/\beta`$, cover the chain next to $`x_3`$
outside the tubes; with $`A_1\ge1>T/(T+1)`$ the direction of $`(3,4)`$
lies in the $`b`$-chart. In the $`\alpha`$-chart the fibre reaches
$`b''\to0`$, and in the $`\lambda`$-chart $`q\to0`$, the null line
$`x_3+\alpha p_1`$ on the cone of $`x_3`$; there the form carries
$`b''^{\,\eta-p}`$, resp. $`q^{\eta-p}`$, and is integrable for
$`\operatorname{Re}p<1+\eta`$.

(3) *The rest.* On the keyhole chain the propagators other than
$`x_{03}^2`$ vanish only on the boundary of the base
$`0<\beta<1`$, $`\rho>0`$, or at the edge $`(3,4)`$:
$`x_{02}^2=-\alpha\beta-\rho`$ and
$`x_{01}^2=x_{02}^2-\beta`$ are negative on the lips, and vanish only as
$`\beta,\rho\to0`$ or $`\alpha,\rho\to0`$, which is the near corner, the
edge $`(2,3)`$ and the prolongation of $`(1,2)`$; $`x_{04}^2`$ vanishes on
the chain only near the edge $`(3,4)`$ (the zero of $`x_{04}^2`$ in
$`u_3`$ is at a distance bounded below outside that tube). All these are
inside the tubes or the regions of parts 1 and 2. What is left:

- $`\beta\to0`$ with $`\rho\ge R\nu_1`$: nothing vanishes, the integrand
  is bounded.
- $`\rho\to0`$ with $`\alpha`$ bounded below: $`x_{02}^2\to-\alpha\beta`$,
  nothing vanishes, $`\rho^\eta`$ is integrable.
- $`\beta\to1`$ with $`\rho`$ bounded below: on the lips
  $`\alpha=(u_3+\rho)/b\to\infty`$, and the integrand in
  $`(b,\rho,u_3)`$ is $`O(b^{2-\operatorname{Re}p})`$.
- $`\beta\to1`$ along the cone of $`x_3`$ with $`\alpha\ge R_x`$: the
  $`u_3`$ integral at fixed $`(b,\rho)`$ is the bracket of Proposition
  R′ (or the lip integral for $`p<0`$), and in $`b`$ the integrand is
  $`O(b^{\eta-\operatorname{Re}p})`$, integrable.
- $`u_3=0`$ elsewhere: the lip integral converges for $`p<0`$, and the
  circle is kept otherwise (Proposition R′).
- Infinity: the integrand decays like $`|\alpha|^{-4}`$ in $`\alpha`$ at a
  fixed base point ("two edges"; not uniformly as $`\beta\to0`$, see the
  table) and, after the $`\alpha`$ integral, like
  $`\rho^{-3}`$ in $`\rho`$, against $`\rho^\eta d\rho`$.

*A dominating function.* For $`-1<p<0`$ on the lips the integrand is
explicit and positive (CUSP_LOCAL_MODEL section 11.1): in
$`(\beta,u_3,y_\perp)`$, with $`b=1-\beta`$,

```math
D_0=b^{2-p}\,u_3^{-1-p}\,(\rho+\beta u_3)^{p-1}\,(\rho+\beta u_3+\beta b)^{-1-p}\,\big((T+1)|y_\perp-y_*|^2+(T+\beta)u_3\big)^{p-1},
```

times $`\rho^\eta\sin^{2\eta}\vartheta`$ from the transverse measure
(normalisation analytic in $`\eta`$). For
$`|\operatorname{Re}\eta|\le\eta_0<\tfrac12`$ the modulus is at most
$`(\rho^{\eta_0}+\rho^{-\eta_0})\sin^{-2\eta_0}\vartheta\,D_0`$. With the circle of the
keyhole kept (Proposition R′, any $`\operatorname{Re}p<1-\eta_0`$), the
bracket is at most the lip integral of the modulus from the radius
$`r=\min\big(r_0(b^2+\tilde\rho),\,R_x^2R_Y/5\big)`$ plus
$`2\pi r\max|g|/|1-e^{2\pi ip}|`$ over the circle, which is $`D_0`$ with
$`p`$ replaced by $`\operatorname{Re}p`$ on the lips and a term of order
$`r^{-\operatorname{Re}p}`$ times the other factors at $`u_3\approx0`$.
The cap does not act in the charts of part 2, where
$`r_0(b^2+\tilde\rho)\le r_0(1+A_1)R_x^2\le R_x^2R_Y/5`$. Without it the
radius grows like $`r_0\rho/\beta`$ as $`\beta\to0`$, and the circle
would enclose the zero of $`x_{04}^2`$ at $`u_3=-b^2c`$ at every
transverse position with $`(T+1)|v-v_*|^2/(T+1-b)<r_0\rho/\beta`$, also
outside the tube. With it, and with $`R_y\ge R_xR_Y`$ for the tube around
$`(2,3)`$, a point of the circle outside a tube stays within a quarter of
the distance to the other zeros, as in part 2. The proof is in
Proposition P′'s checks; without $`R_y\ge R_xR_Y`$ the ratio reaches
0.395 at $`R_y=R_xR_Y/2`$. Since
the bracket does not depend on the radius, the bound may use
$`r_0(b^2+\tilde\rho)`$ wherever that is admissible; otherwise the
circle term at large $`\rho`$ is of order
$`\rho^{-3+\eta_0+\operatorname{Re}p}`$ for $`\operatorname{Re}p>0`$,
still integrable. Outside the tubes and the regions of parts 1
and 2 each factor of $`D_0`$ is bounded below by a positive multiple of
its size on the scale of the region, so the bound is a product of
one-dimensional functions near each end, and the exponents are:

| End, or corner | Bound | Integrable when |
| --- | --- | --- |
| $`u_3\to\infty`$, $`\beta`$ bounded below | $`u_3^{-4}`$ | always |
| $`\beta\to0`$ and $`u_3\to\infty`$, $`\rho\ge R\nu_1`$ | $`\rho^{\eta_0-2}u_3^{-1-\operatorname{Re}p}(\rho+u_3)^{\operatorname{Re}p-1}`$ | $`\eta_0+\max(\operatorname{Re}p,0)<2`$ |
| $`\rho\to\infty`$ (after the $`u_3`$ integral, $`u_3=\rho s`$) | $`\rho^{-3+\eta_0}\,d\rho`$ | $`\eta_0<2`$ |
| $`\beta\to1`$, $`\rho`$ bounded below | $`b^{2-\operatorname{Re}p}`$ | always |
| $`\beta\to1`$ and $`\rho\to\infty`$ | $`b^{2-\operatorname{Re}p}\rho^{-3+\eta_0}`$ | as the two above |
| $`\beta\to1`$ along the cone of $`x_3`$, $`\alpha\ge R_x`$ | $`b^{-\eta_0-\operatorname{Re}p}`$ (circle radius $`\propto b`$, worst case of $`\rho^{\eta}`$) | $`\operatorname{Re}p<1-\eta_0`$ |
| $`\beta\to1`$ and $`\alpha\to\infty`$ | $`b^{2-\operatorname{Re}p}u_3^{-4}`$ | always |
| $`\beta\to0`$, $`\rho\ge R\nu_1`$ | bounded | always |
| $`\beta\to0`$ and $`\rho\to\infty`$ | $`\rho^{-3+\eta_0}`$ | $`\eta_0<2`$ |
| $`\rho\to0`$, $`\alpha`$ bounded below | $`\rho^{-\eta_0}`$ | $`\eta_0<1`$ |
| Tube boundaries | bounded | always |

The second row corrects an earlier version, which gave $`u_3^{-4}`$ for
every $`\beta`$. At fixed $`\rho`$ the decay is only $`u_3^{-2}`$ up to
$`u_3\sim\rho/\beta`$ (internal review 50; checked again from the
propagators). The bound given follows from
$`(\rho+\beta u_3)^{\operatorname{Re}p-1}(\rho+\beta u_3+\beta b)^{-1-\operatorname{Re}p}\le\rho^{-2}`$
and, outside the tube around $`(3,4)`$, from
$`|x_{04}^2|\ge C^{-1}(\rho+|u_3|)`$. Its $`u_3`$ integral is of order
$`\rho^{-1+\max(\operatorname{Re}p,0)}`$ (with a logarithm at
$`\operatorname{Re}p=0`$), so the conclusion does not change.

So the integrand on the rest is dominated, uniformly for
$`|\eta|\le\eta_0`$ when $`\operatorname{Re}p<1-\eta_0`$, and by Morera
its integral is analytic at $`\eta=0`$. The regions partition the chain outside the tubes, with
$`R+R_x<1`$, $`R\nu_1`$ below $`T/(T+1)`$ by more than the width of the
tube around the edge $`(3,4)`$, and the tube radii matched where the
regions meet. Two exponents were checked numerically by the review:
$`\beta\to1`$ at fixed $`\rho`$ (slope $`-2.29`$ against $`2-p=2.3`$),
and the decay $`\rho^{-3}`$.

Numerically (`twisted_cycle.near_x3_region`, $`\eta=0.3`$, $`T=1.7`$, a
fibre box away from the tubes in each chart): the segment and the
circle over $`e^{4\pi i\eta}-1`$ agree to $`10^{-15}`$ in all three
charts for $`p=-0.3`$, $`0.2`$ and $`0.45`$, with the circle of the
keyhole kept in the $`b`$- and $`\lambda`$-charts; and in the $`b`$-chart
with the end of the lips on $`\alpha/b=A_3`$, which moves with $`b`$
(Lemma M). The exact forms of the table are checked symbolically, and
`_x3_fibre` is compared with a direct evaluation from
$`(\alpha,\beta,\rho,u_3)`$ at a real and a complex radial value. The
review recomputed the three fibre integrals from the original variables
with its own quadrature (agreement $`10^{-15}`$ to $`10^{-7}`$), and
repeated the Lemma T2 check at $`T=0.6`$, $`\eta=0.15`$ and with a
moving boundary of the tube around $`(3,4)`$ where the circle lies
inside the tube ($`3\times10^{-13}`$). The case where the keyhole crosses
that boundary is now treated in the coordinates of Proposition T″
(after Lemma M), and was checked there by a later review.

The densities: on the prolongation of $`(1,2)`$, $`r=1+yx`$ and
$`\int_0^1x^{-1-p}(1+yx)^{p-1}dx=(1+y)^p/|p|`$; on $`(2,3)`$,
$`r=1-\beta`$; on $`(3,4)`$, the form of Proposition T″ at $`Y_2=0`$;
on the divisor over $`x_3`$, the form of Proposition T″ at $`b=0`$. The
first three finite parts are elementary. For a general weight the first
three densities are $`2\pi i\,M[F]`$ times the same measures: on the
prolongation of $`(1,2)`$ the loop integral at $`\beta=0`$ is
$`\oint f(\log z)\,dz/z`$ between the lips, whatever $`y`$ is
($`dx/(xr)=-dz/z`$ there, with the ends at $`z=-1`$).

*The divisor over $`x_3`$, exactly.* On it put $`u=x_{03}^2/b^2>0`$ and
$`v=y_\perp/b\in\mathbb R^2`$. Then $`Y=-x_{02}^2/b=u+|v|^2`$ and
$`N_0=-x_{04}^2/(bT)=a(u+|v-v_0|^2)`$ with $`a=(T+1)/T`$ and
$`|v_0|^2=1/a`$, and the density of the table is
$`\pi^{-1}(u+|v|^2)^{p-1}u^{-1-p}[a(u+|v-v_0|^2)]^{p-1}du\,d^2v`$,
symmetric under $`v\to v_0-v`$, which exchanges the two corners. With
the regulator $`(u+|v|^2)^{d_1}[a(u+|v-v_0|^2)]^{d_2}`$ a Feynman
parameter for the $`v`$ integral, a Beta integral in $`u`$ and
$`B(d_2,d_1)`$ give

```math
I(d_1,d_2)=a^{-d_1}\,\frac{\Gamma(-p)\,\Gamma(1-p-d_1-d_2)\,\Gamma(d_1)\,\Gamma(d_2)}{\Gamma(1-p-d_1)\,\Gamma(1-p-d_2)\,\Gamma(d_1+d_2)}
=\frac{1}{|p|}\Big(\frac1{d_1}+\frac1{d_2}\Big)a^{-d_1}+o(1).
```

Near the two corners the regulator is $`Y^{d_1}`$ and
$`a^{d_2-d_1}Y_2^{d_2}`$, so the finite part of each half in its radial
coordinate is $`-\log a/|p|`$. $`\blacksquare`$

Numerically (`twisted_cycle.single_pole_from_faces`,
`twisted_cycle.edge_12_region`):

- In the two regions of part 1 the segment and the circle over
  $`e^{2\pi i\eta}-1`$ agree to $`10^{-15}`$ ($`p=-0.3`$, $`\eta=0.3`$,
  $`T=1.7`$).
- The finite part on the divisor over $`x_3`$, computed as a
  three-dimensional integral, is $`-1.5420802`$ against
  $`-\log((T+1)/T)/|p|=-1.5420784`$ at $`p=-0.3`$, $`T=1.7`$, and
  $`-1.6347159`$ against $`-1.6347154`$ at $`p=-0.6`$, $`T=0.6`$, the
  accuracy of that quadrature. The closed form of $`I(d_1,d_2)`$ agrees
  with an independent quadrature (`twisted_cycle.divisor_over_x3`) to
  $`3\times10^{-11}`$, and a direct
  computation of the finite part with a cutoff on $`|v|^2`$ gives
  $`-\log((T+1)/T)/|p|`$ to $`10^{-19}`$ at three points.
- So $`j_{-1}`$ from the faces is $`-2.7201670`$ and $`-2.3442111`$,
  against $`-2.7201652`$ and $`-2.3442104`$ from the corollary: a
  relative difference below $`10^{-6}`$, which is the accuracy of the
  three-dimensional quadrature.

![The single pole of an edge piece at three squares, and as a sum over the faces of its chain](figures/single_pole.png)

The left panel shows $`\eta\,(J-j_{-2}/\eta^2)`$ for the edge piece of
$`z^{-0.3}`$ at three squares, from the one-dimensional form of
CUSP_LOCAL_MODEL section 11.5: all three tend to the same $`j_{-1}`$,
which is the corollary there. The right panel is the table above at
$`T=1.7`$.

What this adds to Proposition A′: the faces listed, with the
coefficients $`1`$, $`1`$, $`1`$, $`\tfrac12`$, reproduce the exact
single pole, so a divisor left out with a non-zero finite part, or a
wrong coefficient, would show at order 1. (A divisor with zero finite
part would not show; that none is missing is the content of part 3.)
It also shows where the single pole does not come from: the
prolongation of $`(1,2)`$ and the edge $`(2,3)`$ contribute nothing, and
the edge $`(3,4)`$ and the divisor over $`x_3`$ cancel exactly.

**Proposition R′ (weights for which the circle of the keyhole cannot be
shrunk).** Keep the circle. Outside the tubes the lips of the keyhole
reach $`u_3=0`$ only where the other zeros in $`u_3`$ are at a distance
bounded below in the scale of the chart. In the charts of part 1 this
happens only for $`\nu\ge\tilde R`$: the zero of $`x_{02}^2`$ is at
$`u_3=-\nu`$, that of $`x_{01}^2`$ at $`u_3=-\nu-(1-\beta)`$ and that of
$`x_{04}^2`$ at a distance at least $`(1-\delta_Q)/(1+\delta_Q)`$ (Lemma Q″; 0.312 at $`T=1.7`$), so one fixed
$`r_0\le\tilde R/5`$ joins the lips.
- With $`\tilde R/4`$, as an earlier version had it, the ratio to the
  zero of $`x_{02}^2`$ reaches $`1/3`$ where $`\nu=\tilde R-r_0`$. Proof
  (2) below uses a quarter.
- The $`\delta_1`$ of part 2 is dominated by complex $`\beta`$, not by
  the circle. (With the joins of Lemma A‴ on the
tube boundary, the circle is needed from $`\nu\ge\tilde R-r_0`$ on, where
it first meets the outside of the tube.) Near $`x_3`$ (part 2) the circle is
$`|u_3|=r_0(b^2+\tilde\rho)`$, fixed in the fibre of the $`b`$- and
$`\lambda`$-charts, and the $`\alpha`$-chart has lips only. Then:

1. For $`z^p`$ with $`-1<\operatorname{Re}p<1-\eta`$, $`p\ne0`$, the
   $`u_3`$ integral of the keyhole is $`(1-e^{2\pi ip})`$ times

   ```math
   \int_{r_0}^\infty g\,du_3-\frac{1}{1-e^{2\pi ip}}\oint_{|u_3|=r_0}g\,du_3 ,
   ```

   the circle run clockwise from $`\arg u_3=0`$ to $`-2\pi`$, with $`g`$
   the integrand on the lower lip ($`\arg u_3=0`$, the side that
   continues the real $`\alpha`$ line). This does not depend on $`r_0`$, is
   analytic in $`p`$, and for $`p<0`$ is the integral over the lip. So
   every statement of Proposition R holds with $`J`$ continued in $`p`$:
   the finite parts of the table are analytic in $`p`$, given by the
   same expressions with $`|p|`$ replaced by $`-p`$, and their sum is
   $`2(\psi(1)-\psi(1-p))/(-p)`$, the corollary of CUSP_LOCAL_MODEL
   section 11.5.
2. The chain does not depend on the weight. For $`f`$ holomorphic on
   $`|\operatorname{Im}L|<\pi+\delta_1`$ with polynomial growth, with
   $`\delta_1`$ depending on $`r_0/\tilde R`$, $`R`$, $`\nu_1`$ and $`T`$
   (the excursion of $`\operatorname{Im}L`$ beyond $`\pm\pi`$ on the circle
   and for complex radial coordinates; at most 0.677 for $`R=0.05`$, $`\nu_1=0.5`$,
   $`T=1.7`$ by Lemma Q″, dominated by complex $`\beta`$; an earlier version gave the measured value 0.39,
   which an internal review's optimisation exceeds, at 0.4005), the regions of Proposition R
   and Lemma T2 apply to $`f`$ itself. Identifying the keyhole chain with
   the edge piece ("two edges") needs $`|\operatorname{Im}L|<2\pi+\delta`$.
   On the prolongation of $`(1,2)`$ and the edges $`(2,3)`$ and $`(3,4)`$
   the densities are $`2\pi i\,M[F]`$ times the measures of the table
   without the factor $`1/|p|`$, in the normalisation $`A/\kappa_\eta`$. On
   the divisor over $`x_3`$ the density depends on more of $`f`$ than
   $`M[F]`$; its finite part is $`-2\pi i\,M[F]\log((T+1)/T)`$ for $`z^p`$
   and, by linearity, for superpositions of powers, and is not shown for
   a general $`f`$.

*Proof.* (1) On the lower lip, which continues the real $`\alpha`$
line, $`\arg u_3=0`$; on the upper lip $`-2\pi`$; $`g`$ carries
$`u_3^{-p}`$, so the upper lip is $`e^{2\pi ip}`$ times the lower one.
The keyhole runs in along the upper lip, counterclockwise round
$`u_3=0`$ and out along the lower lip, so it is
$`(1-e^{2\pi ip})\int_{r_0}^\infty g-\oint g`$ with the circle run
clockwise from $`\arg u_3=0`$ to $`-2\pi`$. For $`p<0`$ the circle
term tends to 0 with $`r_0`$; the expression is independent of $`r_0`$ by
Cauchy's theorem in the annulus, and analytic in $`p`$ away from the
integers. (2) For $`|u_3|\le r_0`$ the bounds of part 1 hold: the three
near invariants are linear in $`u_3`$ and $`r_0`$ is below a quarter of
the distance to their zeros, and $`-x_{04}^2/T`$ differs from $`1+u_3`$
by at most $`C(R+\sqrt{R\nu_1})(1+|u_3|)`$. So the fibre integrals are
holomorphic in the radial coordinate on the same discs, and Lemma T2
applies as before, in the charts of part 1 and in the $`b`$- and
$`\lambda`$-charts next to $`x_3`$, whose radial coordinates are
functions of the base point, so that the keyhole is a fibre (the
$`\alpha`$-chart has lips only). On
the circle $`\operatorname{Im}L`$ runs continuously from $`-\pi`$ to
$`\pi`$, up to the excursion stated. The finite parts are closed forms in
$`p`$ (the divisor over $`x_3`$ through $`I(d_1,d_2)`$, which contains
$`\Gamma(-p)`$), so the identity of their sum continues from $`p<0`$.
$`\blacksquare`$

Status: proved in the charts of part 1; next to $`x_3`$ written out in
the $`b`$-, $`\lambda`$- and $`\alpha`$-charts (the $`\lambda`$-chart
removes the step left open before), reviewed with corrections; the
boundary of the tube around $`(3,4)`$, where it crosses the keyhole, is
handled in the coordinates of Proposition T″ (reviewed, with the
outer end of that region joined to the lips).
Numerically (`keyhole_bracket_rule`, `edge_12_region` with
`keep_circle`, $`\eta=0.3`$, $`T=1.7`$):

- For $`g=u^{-1-p}(1+u)^{-2}`$ the bracket is
  $`\Gamma(-p)\Gamma(2+p)`$ to $`3\times10^{-7}`$ or better at
  $`p=0.2,0.45,-0.4,0.3+0.5i`$, and the same for $`r_0=0.3`$ and $`0.01`$.
- In both charts of part 1, at $`p=-0.3`$ the integral with the circle
  kept equals the integral over the lip to $`3\times10^{-11}`$; at
  $`p=0.2`$, where the circle cannot be shrunk, the segment and the
  circle over $`e^{2\pi i\eta}-1`$ agree to $`10^{-15}`$, and the value
  does not change when $`r_0`$ goes from $`0.0125`$ to $`0.004`$ (to
  $`10^{-15}`$).

The last two are consistency checks: Lemma T2 holds for any fixed rule
in the fibre variables. Against the review's independent continuation
(integration by parts in $`u_3`$) the region values agree to
$`3\times10^{-6}`$ in the $`\rho`$ chart and to $`10^{-3}`$ in the
$`\beta`$ chart at `n=12`; the latter came from a rule that did not
resolve the end $`u_3=\tilde R-\nu`$ as $`\nu\to\tilde R`$, which is now
graded, and the $`\beta`$-chart values at `n=12` and `n=24` now agree to
$`5\times10^{-7}`$ ($`p=0.2`$) and $`3\times10^{-10}`$ ($`p=-0.3`$). A
review re-derived the proposition, confirmed the continuation at the
fibre and region level for real and complex $`p`$ and for log weights,
and found the sign of the keyhole relation and the names of the lips
reversed, a single radius claimed where it does not hold near $`x_3`$, a
wrong statement of the densities for general weights, and over-stated
summaries; the corrections are in the text.

**Where the attachment stops.** The statement asked for is: the
Lorentzian contour near each cusp, on the resolved space, is homologous
to the local regularised chain, and everything else contributes at most
a single pole. How far that is established:

- *In the model*: all of it, Theorem A, on a slab through the cusp, for
  weights that grow more slowly than $`|z|^\eta`$.
- *For the full integral, as integrals*: Proposition A′, for powers; for
  the benchmark weights by the superposition of CUSP_LOCAL_MODEL section
  12. The single-pole bound is that of the edge-piece theorem. It is now
  sharper: an edge piece is $`\kappa_\eta(2/\eta^2)\mathcal L_\eta[F]+O(1)`$
  with the regulated circle functional $`\mathcal L_\eta`$, for $`z^p`$ at
  every square and either sign of $`\varrho`$ (the continued pieces), and
  for the weights of section 12 with spacelike diagonals
  (CUSP_LOCAL_MODEL section 11.5, corollary); and the regulated integral
  is known through first order in $`\eta`$ in all three regions
  (GATE_6_BOUNDS, Corollary M′).
- *For the full integral, as chains near the edges*: Proposition A″,
  for the reduced form with the transverse angle integrated, in tubes
  around the edge $`(2,3)`$ and around the edge $`(3,4)`$ up to the
  hyperplane $`\beta=0`$, with all three corners. It starts from the
  keyhole chain, to which the real domain with $`-i0`$ is brought slice
  by slice by the "two edges" theorem.
- *The rest of the keyhole chain, as chains*: Proposition R, for
  powers with $`-1<p<0`$, and Proposition R′, with the circle of the
  keyhole kept, for $`-1<\operatorname{Re}p<1-\eta`$, $`p\ne0`$, and for
  weights holomorphic with polynomial growth on
  $`|\operatorname{Im}L|<\pi+\delta_1`$. Outside the tubes the chain meets, one at a
  time, the prolongation of the edge $`(1,2)`$ beyond $`x_2`$ and the
  divisor over the cusp $`x_3`$ between its two corners. Next to the
  first it is two chains with one circle; next to the second, three
  charts with one circle each (exponent $`2\eta`$); the rest has no
  pole. Parts 2 and 3 are written out, with Lemma M for the
  boundaries that move with the radial coordinate, and reviewed with
  corrections. The two steps that review left open, the tube around
  $`(3,4)`$ where it crosses the keyhole and a dominating function for
  part 3, are now written out and were reviewed in turn, with two
  corrections (the outer end of the region near $`(3,4)`$ joined to the
  lips; the circle radius in part 3 capped). The sum over the
  faces reproduces the exact single pole, the divisor over $`x_3`$
  exactly and the rest to $`10^{-6}`$.
- *First constraint: the attachment cannot be global in $`y`$.* The
  product chain $`Q`$ of the model is not a chain for the full integrand.
  For real $`\beta\in(0,1)`$, $`y>0`$ and $`\vartheta`$ the far propagator
  is $`A+Bx+C\sqrt{1-x}`$ with $`A,B>0`$, and its zeros in $`x`$ are real
  and lie in $`(-\infty,0]`$. On $`Q`$, where $`|x|=1`$, it therefore
  vanishes exactly at $`x=-1`$ on the surface
  $`(1-\beta)-y\,(1-2\beta-\beta/T)=(c/T)\sqrt{2\beta(1-\beta)y}\,\cos\vartheta`$,
  which at $`\beta=0`$ is $`y=1`$, the cusp $`x_1`$. Inside the disc
  through which the $`x`$ contour is moved the zero runs over
  $`[-1,0]`$, and reaches the centre $`x=0`$ at
  $`y=T(1-\beta)/((T+1)\beta)`$, $`\vartheta=0`$, a point of the edge
  $`(3,4)`$. Outside the tubes the chain has to stay the keyhole chain;
  there Propositions R and R′ treat it one divisor at a time for the
  powers and weights they cover; otherwise only the bound on the
  integral is known.
- *Second constraint: the rotated ray of Theorem A is not a chain for
  the full integrand.* With $`\rho=re^{i\psi}`$ and $`\alpha`$, $`\beta`$
  real,
  $`\operatorname{Im}x_{04}^2=\sin(\psi/2)\sqrt r\,\big(c\cos\vartheta-2\sqrt r\cos(\psi/2)\big)`$,
  which is positive for small $`r`$ when $`\cos\vartheta>0`$, and
  $`x_{04}^2`$ vanishes on $`\Lambda_\psi`$ at
  $`\sqrt r=c\cos\vartheta/(2\cos(\psi/2))`$ for a real $`\alpha`$. This
  is harmless next to the cusp, where $`x_{04}^2`$ is close to $`t`$, but
  it means that $`\Lambda_\psi`$ cannot be the global starting chain: for
  the full integrand that has to be $`\Sigma`$.
- *From these chains to the contour $`\Sigma`$ of GATE_6_CONTOUR*: close
  to a cusp only the frame field of that cusp is switched on. Over the
  triangle of the frame ($`\beta\ge0`$, $`\alpha\le0`$) it is exactly the
  transverse dilation $`y_\perp\to(1+i\nu)y_\perp`$, so there $`\Sigma`$
  is the germ at the cusp of $`\Lambda_\psi`$ with $`\psi=2\arctan\nu`$,
  up to a reparametrisation of the ray (checked on a sample of points to
  $`10^{-9}`$). Outside the triangle $`\Sigma`$ has in addition a
  longitudinal displacement of order $`\kappa`$, which makes $`\beta`$
  complex. What it adds to the imaginary parts of the three near
  invariants is not positive (GATE_6_CONTOUR section 2), so scaling it to
  zero keeps the chain on the same side of the three cones. Whether the
  integrals are dominated uniformly along that scaling has not been
  checked, and farther from the cusp $`\Sigma`$ is built from the other
  fields, where $`\Lambda_\psi`$ is no guide. Nothing of this passage is
  carried through. The proved link between $`\Sigma`$ and the real
  domain is CUSP_LOCAL_MODEL Theorems 13.2 and 13.3, which are equalities
  of integrals.
- *A timelike diagonal*: as integrals the double and single poles are
  known in all three regions (GATE_6_BOUNDS, Corollary M′), and for each
  edge piece (CUSP_LOCAL_MODEL section 11.5, corollary, which covers
  both signs of $`\varrho`$). As chains: for $`s<0`$, $`t>|s|`$ the edge
  $`(2,3)`$ piece of CUSP_LOCAL_MODEL section 14, "the piece that
  works", satisfies Proposition A″ with the substitutions of the
  paragraph "The timelike piece that works", proved in the same way and
  checked numerically; its second far corner lies on the prolongation
  of the edge $`(3,4)`$ beyond $`x_3`$. By the relabelling of section
  11.3 the piece that works in the other region is the edge $`(4,1)`$.
  Proposition R has not been redone for it. The other piece has an
  explicit obstruction. Take $`s=1`$, $`t=-T`$, $`0<T<1`$ and
  $`0<\beta<T`$. The zeros of $`x_{02}^2`$ and $`x_{01}^2`$ in $`\alpha`$
  lie in the upper half plane and those of $`x_{03}^2`$ and $`x_{04}^2`$ in
  the lower, and the zeros of $`x_{01}^2`$ and $`x_{03}^2`$, at
  $`(\rho-\beta)/\beta`$ and $`-\rho/(1-\beta)`$, have the same real part
  exactly when $`\rho=\beta(1-\beta)`$: there they pinch the real
  $`\alpha`$ line from opposite sides, at a distance proportional to the
  displacement $`\varepsilon`$. This surface is the set of points null
  from both $`x_1`$ and $`x_3`$, which are timelike separated. No
  deformation in $`\alpha`$ at real $`(\beta,y_\perp)`$ avoids a pinch, so
  for this piece there is no keyhole chain over the real transverse
  domain on which the form stays away from the cones: a chain must give
  the transverse position an imaginary part near that surface, as the
  contour $`\Sigma`$ does. In addition, with the cut along $`u_3>0`$
  the zero of $`x_{04}^2`$ lies on the cut where
  $`(T-\beta)u_3=(1-T)|y_\perp-y_*|^2`$, and moving the cut moves a
  factor $`e^{\pm2\pi ip}`$ between this piece and the other, so only
  their sum is a chain-level object. The timelike chain comparison for
  this piece is therefore part of the passage from $`\Sigma`$ below, not
  a separate step. As an integral the piece is the continuation of the
  one-dimensional form (CUSP_LOCAL_MODEL section 14), and its single
  pole is given by the corollary of section 11.5
  (`tests/test_single_pole.py` checks the pinch).

So no step has failed, and two constraints are explicit: the
attachment is local, and the rotated ray is not a chain for the full
integrand. With spacelike diagonals and the benchmark weights the
double pole is now reached from the local chains as follows: the
integral over $`\Sigma`$ equals the limit of the displaced integral,
and that is half the sum of the two edge pieces as iterated integrals
(CUSP_LOCAL_MODEL Theorems 13.3 and 13.2, equalities of integrals); each
edge piece is an integral over a keyhole chain ("two edges", slice by
slice); in the tubes, after the transverse angle is integrated, the
keyhole chain is homologous to the three regularised local chains plus
chains with one circle or none (Proposition A″, as chains); and the
rest is $`O(1/\eta)`$ (Proposition A′ with the superposition of section
12, as an integral; Propositions R and R′ give it one divisor at a
time, as chains). For a fixed power with $`\operatorname{Re}p\ne0`$ the first step is not available
as $`\eta\to0`$, since Theorem 13.4 needs
$`|\operatorname{Re}p|<\min(\eta,\tfrac12-\eta)`$. What is missing for a
theorem about chains throughout was, with spacelike diagonals, the
cusp-cap estimate of Proposition H at $`\varepsilon=0`$; it is now written
out (Lemmas H5″, H7). GATE_6_PROOF condition 2 also asks for a resolved complement, for one
chain from $`\Sigma_1`$ to $`K`$, and for the capped-lift geometric
cycle (section 7, after Proposition H at $`\varepsilon=0`$). With a
timelike diagonal, a chain for the piece with the pinch is missing.

On those two equalities. For every $`\varepsilon>0`$ they can be read
as statements about chains, for the form with $`x^2-i\varepsilon`$: the
proof of CUSP_LOCAL_MODEL Theorem 13.3 moves the real domain to
$`\Sigma`$ through the family $`x_0+i\lambda V`$ without meeting a zero,
and Theorem 13.2 closes the $`\alpha`$ contour slice by slice on the
keyholes at displacement $`\varepsilon`$ (a proof by Fubini and Cauchy
in each slice; reading it as a homology needs an integrable form on the
swept chain, which is not written). The limit
$`\varepsilon\to0`$ is then taken on the integrals, on $`\Sigma`$ by
dominated convergence and on the keyholes inside the edge pieces. At
$`\varepsilon=0`$ the real domain is not a chain in the complement of
the cones, so a homology between $`\Sigma`$ and the keyhole chain has to
avoid it: a deformation of $`\Sigma`$ that closes the $`\alpha`$ contour
directly, kept off the cones all the way. With spacelike diagonals such
a deformation exists, as follows.

**Proposition H (from the contour to the keyhole chain, spacelike
diagonals).** Let the square have spacelike diagonals and satisfy the
hypotheses of CUSP_LOCAL_MODEL Theorem 13.3, and let
$`0<\eta<\tfrac12`$. Let the weight be as there, with
$`W>2\pi+4e+4\arctan(2h_0/w)`$ ($`h_0`$ and $`w`$ below); for
$`F=z^p`$ take $`|\operatorname{Re}p|<\min(\eta,\tfrac12-\eta)`$, as in
Theorem 13.4. Write

- $`p_1=x_2-x_1`$;
- $`a_i(x)=2p_1\cdot(x-x_i)`$, the coefficient of $`\alpha`$ in
  $`x_{0i}^2`$;
- $`s_i(x)=-x_{0i}^2/a_i`$, the zero of $`x_{0i}^2`$ on the line
  $`x+\mathbb Rp_1`$, measured from $`x`$;
- $`L_{12}=x_1+\mathbb Rp_1`$, $`L_3=x_3+\mathbb Rp_1`$,
  $`L_4=x_4+\mathbb Rp_1`$.

Deform $`\Sigma`$ in three steps:

1. *Shrink.* $`x+i\lambda(x)V(x)`$, with $`\lambda`$ going from 1 to
   $`\sigma=\min(1,v_{\max}/|V|)`$.
2. *A null field.* $`x+iU_t(x)`$ with $`U_t=(1-t)\sigma V+tW`$,
   $`0\le t\le1`$, and $`W=h\,p_1`$, where

   ```math
   h(x)=\pm h_0\,c(x)\tanh\big(s_*(x)/w\big),\qquad c(x)=\min\big(1,d(x)/\delta_1\big).
   ```

   - $`s_*`$ is the midpoint of the gap between the zeros $`s_i`$ that
     need $`h>0`$ (those with $`a_i<0`$) and those that need $`h<0`$.
   - The sign makes $`h`$ positive on the side of the first group.
     If one group is empty, $`h=\pm h_0c`$ with the sign of the other.
   - $`d`$ is the Euclidean distance to the nearest cusp.
   - $`\delta_1>\max\big(4,\,96C_1/\min_j|D_j|\big)\,h_0^2|p_1|/w`$, with
     $`C_1=\max_k|p_k\cdot p_1|`$; this is $`5.0\times10^{-9}`$ for the
     default contour, and $`\delta_1=0.02`$ is used. Lemma H2 needs half
     of this; the factor 2 is used at $`\varepsilon=0`$ (after the proof
     of (b)).
3. *Closing.* At fixed $`(\beta,y_\perp)`$ the contour
   $`\alpha+ih(\alpha)`$ is closed onto the keyholes.

Then:

- (a) For $`0\le t<1`$ the displaced invariants vanish on the swept chain
  only on the edges. At $`t=1`$ they vanish only on the edges and on
  $`L_{12}`$, $`L_3`$, $`L_4`$.
- (b) The integrals of the form over $`\Sigma`$, over the end chain
  $`\Sigma_1=\{x+iW(x)\}`$ and over $`K`$ are equal. As chains, this is a
  homology at fixed $`\varepsilon`$ followed by $`\varepsilon\to0`$ on
  the integrals, as stated at the end of the proof; "faces of period
  zero" below means exactly that.

The factor $`c`$ is new. Without it (a) fails near $`x_3`$ and $`x_4`$
(below).

*The null field near its sign change.* Along the line $`x+sp_1`$ the
sign of $`h`$ is that of $`\pm\tanh((s_*-s)/w)`$. It changes once, at
$`s_*`$, and the two groups of zeros lie on opposite sides of $`s_*`$.

**Lemma H1.** Off the three lines:

1. $`|h|\le h_0\,c\,\min(1,|s_*|/w)`$.
2. If $`x_{0i}^2`$ and $`x_{0j}^2`$ need opposite signs, then
   $`|s_*|\le|s_i|+|s_i-s_j|`$.
3. Suppose $`h\,a_i>0`$, so that $`x`$ is *on the wrong side for
   $`i`$*. Then $`s_*`$ lies between 0 and $`s_i`$. So $`|s_*|\le|s_i|`$,
   and $`|s_i-s_*|`$ is at least half the gap $`g`$ between the groups.
   Hence

   ```math
   |h\,a_i|\le\frac{h_0}{w}\,|x_{0i}^2|,\qquad |a_i|\,g\le2\,|x_{0i}^2| .
   ```

*Proof.*

1. $`|\tanh u|\le|u|`$.
2. $`s_*`$ lies between any two zeros of opposite groups.
3. Up to a common sign, the sign of $`h`$ at $`x`$ is that of
   $`\tanh(s_*/w)`$, and at $`s_i`$ it is that of
   $`\tanh((s_*-s_i)/w)`$. They differ exactly when $`s_*`$ lies between
   0 and $`s_i`$. Then
   $`|h\,a_i|\le(h_0/w)|s_*||a_i|\le(h_0/w)|s_i||a_i|=(h_0/w)|x_{0i}^2|`$.
   $`\blacksquare`$

The point of 3 is that $`1/|a_i|`$ cancels. Near the hyperplane
$`a_i=0`$ the zero $`s_i`$ runs away along the line, and the half-gap
argument of the earlier version failed there. On the wrong side,
however, the contribution of the null field is bounded by the invariant
itself. `contour_homology.wrong_side_check` finds no violation on 3 312
wrong-side pairs.

*The margin.* Write $`n_i=x-x_i`$, $`\tilde V=\sigma V`$ and

```math
K_i=|\tilde V^2|+2|h||\tilde V\cdot p_1|,\qquad b_i=-\tilde V\cdot n_i .
```

Since $`p_1^2=0`$, we have
$`U_t^2=(1-t)\big[(1-t)\tilde V^2+2th\,\tilde V\cdot p_1\big]`$. So
$`|U_t^2|\le(1-t)K_i`$, and

```math
x_{0i}^2(x+iU_t)=x_{0i}^2-U_t^2+i\big[-2(1-t)\,b_i+t\,h\,a_i\big].
```

**Lemma H2 (margin).** Let $`N_i`$ be the set where $`h\,a_i>0`$ and
$`|x_{0i}^2|\le2K_i`$. On $`N_i`$, $`b_i>0`$ and

```math
\text{(M)}\qquad \frac{h_0}{w}\,K_i\le b_i .
```

*Proof.* On $`N_i`$,
$`|x_{0i}^2|\le2K_i\le2v_{\max}^2+4h_0v_{\max}|p_1|<\delta_0/2`$. If
$`b_i=0`$ then $`V=0`$ (Lemma 6, or $`c_{\rm out}`$ below), so $`K_i=0`$
and $`x`$ is a real point of the cone where $`V=0`$, hence on an edge,
where $`h\,a_i=0`$. So $`b_i>0`$ on $`N_i`$.

*Inner zone.* The frame $`i+2`$ is off.

- By Lemma 5,
  $`-V\cdot n_i\ge B:=\sum_jm_j\big(\tfrac{\kappa|D_j|}2\Psi_j+\nu\rho_j\big)`$.
- By Lemma 6, $`|V|^2\le\theta B`$.
- Since $`h_0\theta/w\le\tfrac12`$, (M) follows from

  ```math
  \text{(M}')\qquad 4\,\frac{h_0}{w}\,|h|\,|V\cdot p_1|\le -V\cdot n_i .
  ```

In the frame $`j`$,
$`V_j\cdot p_1=\mp\kappa(d_\beta\,p_{j-1}\cdot p_1+d_\alpha\,p_j\cdot p_1)+\nu\,y_\perp\cdot p_1`$,
where

- $`|d|\le4\sqrt{\Psi_j}`$;
- $`|y_\perp\cdot p_1|\le B_{1,j}\sqrt{\rho_j}`$, with $`B_{1,j}`$ the
  largest value of $`|y\cdot p_1|/\sqrt\rho`$ over transverse $`y`$;
- $`B_{1,j}=0`$ in the frames of $`x_1`$ and $`x_2`$, which contain
  $`p_1`$.

Using $`a\sqrt\Psi\le\tfrac{\kappa|D|}4\Psi+a^2/(\kappa|D|)`$ and the
same for $`\sqrt\rho`$ in each frame, (M′) holds wherever

```math
\text{(M}'')\qquad B\ \ge\ E\,h^2,\qquad
E=6\Big(\frac{h_0}{w}\Big)^2\max_j\Big(\frac{512\,\kappa C_1^2}{|D_j|}+8\nu B_{1,j}^2\Big),
\qquad C_1=\max_k|p_k\cdot p_1| .
```

For the default contour, $`E=1.2\times10^{-13}`$ and
$`Eh_0^2=1.2\times10^{-25}`$ (`contour_homology.margin_constants`).
$`B`$ vanishes only on the flat triangles of the active frames, and
these meet the cone of $`x_i`$ only on edges. So (M″) can fail only very
near an edge. There are three cases.

- *The edge $`(1,2)`$, away from the cusps.*
  - Only the frames of $`x_1`$ and $`x_2`$ are on, and $`p_1`$ lies in
    both frame planes.
  - The longitudinal coefficient that multiplies the other frame vector
    vanishes near the edge: $`\Psi=\phi(-\beta)`$ in the frame of
    $`x_2`$, and $`\phi(\alpha)`$ in that of $`x_1`$.
  - So $`V\cdot p_1=0`$, and (M′) is trivial.
- *A closing edge $`(j,j+1)`$*, with $`i\in\{j,j+1\}`$ and $`k`$ the other
  cone of the edge. The field itself controls $`h`$ there.
  - By Lemma H1(2), $`|h|\le(h_0/w)(|s_i|+|s_i-s_k|)`$.
  - In the frame of an end of the edge, let $`\zeta`$ be the null
    coordinate across the edge and $`\xi`$ the one along it. Then
    $`x_{0k}^2-x_{0i}^2=\pm\zeta D`$ and $`\rho\ge|\xi\zeta D|-2K_i`$.
  - Away from the cusps, $`|a_i|`$, $`|a_k|`$ and $`|\xi|`$ are bounded
    below.
  - So $`|h|\le C(h_0/w)(K_i+(B+\nu K_i)/\nu)`$, with
    $`K_i\le\theta B+2|h||p_1|\sqrt{\theta B}`$; the term in $`|h|`$ on
    the right is absorbed.
  - Hence $`Eh^2\le C'E(h_0/w)^2(B/\nu)^2\le B`$, since $`B\le|V||n_i|`$
    is small.
- *Within $`\delta_1`$ of a cusp $`x_j`$.*
  - Only the frames $`j-1`$, $`j`$, $`j+1`$ can be on, and $`x_j`$ is a
    vertex of each of their triangles. Since $`|h|\le h_0d/\delta_1`$,
    (M″) asks $`B\ge Eh_0^2d^2/\delta_1^2`$. It can fail only where, in a
    frame that is fully on, $`\rho<2\times10^{-15}d^2`$ and
    $`\Psi<3\times10^{-14}d^2`$.
  - On the wrong side, Lemma H1 gives
    $`|h|\le h_0c\,|s_i|/w\le2(h_0/w)(d/\delta_1)K_i/|a_i|`$. With
    $`K_i\le\theta B+2|h||p_1|\sqrt{\theta B}`$ this gives $`Eh^2\le B`$
    unless $`|a_i|\lesssim10^{-15}d^2`$. Together with
    $`|x_{0i}^2|\le2K_i`$, that puts $`x`$ next to $`L_i`$. In the ball of
    $`x_j`$ this happens only for $`i=j`$, and for $`i\in\{1,2\}`$ at
    $`x_1`$ and $`x_2`$.
  - At $`x_3`$ and $`x_4`$ the line $`L_j`$ is transverse to the frame
    plane: on it $`\rho_j=c_j\lambda^2`$ with $`c_3=-s(s+t)/t`$ and
    $`c_4=-t(s+t)/s`$, both positive. So (M″) holds next to it.
  - At $`x_1`$ and $`x_2`$, next to $`L_{12}`$, the frames on are those of
    $`x_1`$ and $`x_2`$, which contain $`p_1`$. So
    $`V\cdot p_1=\mp\kappa\sum_km_k\,d_{\perp,k}\,p_{\perp,k}\cdot p_1`$,
    where $`d_\perp`$ is the coefficient of the other frame vector.
    - On the side of the edge, $`d_\perp=0`$, as for the edge $`(1,2)`$.
    - Behind $`x_1`$ and beyond $`x_2`$, $`d_\perp=\ell^2`$ for the one
      positive $`\ell`$. So $`|d_\perp|\le(3\Psi)^{2/3}`$ and
      $`(3\Psi)^{1/3}\ge d/(2|p_1|)`$, and (M′) holds frame by frame
      when $`\delta_1\ge48|p_1|C_1h_0^2/(\min_j|D_j|\,w)`$.
    - The bound $`|d|\le4\sqrt\Psi`$ is not enough there. On $`L_{12}`$
      within $`10^{-14}`$ of $`x_1`$ and $`x_2`$, (M″) fails by a factor
      of up to $`6\times10^3`$, while (M) holds with ratio
      $`3\times10^{-9}`$ (a review, at 120 digits).
  - Along the closing edges $`|a_i|\ge c\,d`$ at all four cusps, since
    $`p_1\cdot p_k\ne0`$ for $`k=2,3,4`$.

*Outside the strips $`S_j^\pm`$ and the balls of radius $`\delta_1`$.*
Here $`B\ge B_*=1.2\times10^{-24}\ge9\,Eh_0^2`$ on
$`\{|x_{0i}^2|\le2K_i\}`$ in the ball, so (M″) holds. (Numerically the
smallest value is about $`1.0\times10^{-14}`$, on the prolongations of
the edges beyond the cusps at distance $`\delta_1`$, where
$`B=\kappa|D|\ell^3/6`$ with $`\ell=\delta_1/|p_j|`$.
`contour_homology.lower_bound_outside_strips`, which samples near the
strips, finds $`2\times10^{-14}`$. `small_B_points_in_strips` checks the
contrapositive: every point of the cones it builds with $`B<B_*`$ lies
in a strip.) (On the larger
$`\delta_0/2`$-neighbourhood $`B`$ does vanish, on flat triangles near
the cusps.)

Proof. Take $`j\in\{i-1,i,i+1\}`$ with $`m_j=1`$ (H1), and suppose
$`B<B_*`$. Then:

1. $`B\ge\tfrac{\kappa|D_j|}2\Psi_j+\nu\rho_j`$, so $`\rho_j<B_*/\nu=8\times10^{-18}`$
   and $`\Psi_j<2B_*/(\kappa\min|D|)=1.1\times10^{-16}`$.
2. Since $`\Psi_j<\tfrac13`$ and $`\phi\ge\tfrac13`$ on $`[1,\infty)`$,
   every $`\ell_k(P_j)`$ is below 1, where $`\phi(\ell)=\ell^3/3`$. So
   every $`\ell_k(P_j)`$ is at most
   $`\epsilon=(3\cdot1.1\times10^{-16})^{1/3}=7\times10^{-6}`$. The
   triangle enlarged by $`\epsilon`$ has its vertices within
   $`\sqrt5\,\epsilon`$ of those of $`T`$, so it lies within
   $`\sqrt5\,\epsilon\le2.24\,\epsilon`$ of $`T`$.
3. $`x_{0i}^2=q_i-\rho_j`$ with $`q_i`$ one of $`\alpha\beta D`$,
   $`\alpha D(\beta-1)`$, $`\beta D(1+\alpha)`$. With
   $`|x_{0i}^2|\le2K_i\le7.7\times10^{-12}`$ this gives
   $`|q_i|\le7.8\times10^{-12}`$.
4. So one of $`|\alpha|`$, $`|\beta|`$, $`|1-\beta|`$, $`|1+\alpha|`$ is at
   most $`(7.8\times10^{-12}/\min|D|)^{1/2}=2.7\times10^{-6}`$. With 2,
   $`P_j`$ is within $`2\times10^{-5}`$ of an edge of $`T`$ on the cone
   ($`\alpha=0`$ or $`\beta=0`$) or of one of the vertices $`x_{j\pm1}`$.
   In addition $`\rho_j<8\times10^{-18}`$.
5. Such a point lies in a strip.
   - Near $`\alpha=0`$ with $`\beta\le1-b_0`$ it lies in $`S_j^+`$,
     since $`|\alpha|\le2\times10^{-5}<a_1=1.07\times10^{-3}`$,
     $`\beta\ge-2\times10^{-5}>-a_1`$ and $`\rho_j<\rho_1=2.3\times10^{-7}`$.
     Near $`\beta=0`$ with $`-\alpha\le1-b_0`$ it lies in $`S_j^-`$.
   - If $`\beta>1-b_0`$, pass to the frame of $`x_{j+1}`$. With
     $`u=2p_{j-1}\cdot p_{j+1}=-(D_j+D_{j+1})`$, exactly:
     - $`\beta'=\alpha D_j/D_{j+1}`$;
     - $`\alpha'=\beta-1+(\alpha u+2y_\perp\cdot p_{j+1})/D_{j+1}`$;
     - $`\rho_{j+1}=\alpha^2D_ju/D_{j+1}+2\alpha D_j\,y_\perp\cdot p_{j+1}/D_{j+1}+\rho_j`$.
   - Here $`|D_j/D_{j+1}|\le2.7`$, $`|u/D_{j+1}|\le3.7`$,
     $`D_ju/D_{j+1}\le10.7`$ and
     $`|y_\perp\cdot p_{j+1}|\le|p_{j+1}|B_j\sqrt{\rho_j}\le10^{-8}`$.
   - So $`|\beta'|\le6\times10^{-5}<a_1`$, $`\alpha'\le10^{-4}<a_1`$,
     $`-\alpha'<b_0+10^{-4}\le1-b_0`$ by (S0), and
     $`\rho_{j+1}\le4.3\times10^{-9}<\rho_1`$: the point lies in
     $`S_{j+1}^-`$.
   - Symmetrically, near $`\beta=0`$ with $`-\alpha>1-b_0`$ it lies in
     $`S_{j-1}^+`$.

So $`B<B_*`$ does not occur outside the strips; the balls are not even
needed for this step. A review checked the step-5 formulas on 200 000
points. The
constants $`a_1`$, $`\rho_1`$, $`\min|D|`$ are those of the certificate
(`feynman_contour.certificate`). $`\blacksquare`$

*Blend and outer zones.* Here $`r\ge R`$, and Lemma H2′ gives $`-V\cdot n_i\ge c_{\rm out}|V|`$ on $`N_i`$. So (M) needs
$`(h_0/w)(v_{\max}+2h_0|p_1|)\le c_{\rm out}`$, that is $`8\times10^{-11}`$, and the lemma gives $`c_{\rm out}\ge3\times10^{-3}`$ at the squares listed there. $`\blacksquare`$

**Lemma H2′ (the constant $`c_{\rm out}`$).** Assume the conditions of GATE_6_CONTOUR section 9. Let $`x`$ be real, $`r=|x-c|\ge R`$, and $`|x_{0i}^2|\le\delta_0`$ if $`r\le2R`$, $`|x_{0i}^2|\le\omega r`$ if $`r\ge2R`$. Then
$`-V\cdot n_i\ge c_{\rm out}|V|`$ with $`c_{\rm out}=\min(c_{\rm far},c_{\rm in})>0`$, where, with $`M`$ the margin of (C1) and $`c_u,\omega`$ those of (I),

```math
c_{\rm far}=\min\Big(\frac M{R+\tau_0},\ \frac{2R\,(c_u-\omega)}{2R+\tau_0}\Big),\qquad
c_{\rm in}=\min\Big(\frac{\kappa DX_0}{4a},\ \frac{\nu aX_0}{2e^2},\ \frac{\nu Y_0}{2e},\ \frac{\kappa DeY_0}{4a^2}\Big),
```

$`D=\min_j|D_j|`$, $`a=4\sqrt2\,\kappa P`$, $`e=\nu B`$, and for any $`0<s<1`$ with $`\ell_*:=\tfrac12\big(\tfrac{s(R-\Delta)}{2P}-1\big)>0`$: $`X_0^2=\tfrac13\min(\ell_*^2,\ell_*^3)`$, $`Y_0=(1-s)(R-\Delta)/B`$.

*Proof.*
1. *The far field.* Near the cone $`\Theta=1`$ ((C2) and (I)), so $`V_{\rm out}=-\kappa'(n+u)`$ and $`|V_{\rm out}|=\kappa'|x-c_\mp|\le\kappa'(r+\tau_0)`$.
   - For $`|n^2|\le\delta_0`$, (C1) gives $`-V_{\rm out}\cdot n=\kappa'(n^2+n\cdot u)\ge\kappa'\big[(\tau_0-2\Delta)(r/\sqrt{17}-\Delta)-\delta_0-\Delta\sqrt{\delta_0}\big]`$. Divided by $`\kappa'(r+\tau_0)`$ this increases with $`r`$. At $`r=R`$ it is $`M/(R+\tau_0)`$. This holds at every $`r\ge R`$. On $`N_i`$, $`|n^2|<\delta_0/2`$, so the set on which Lemma H2 uses the constant is covered.
   - For $`r\ge2R`$ and $`|n^2|\le\omega r`$, Lemma 9's proof gives $`n^2+n\cdot u\ge(c_u-\omega)r`$, and $`r/(r+\tau_0)\ge2R/(2R+\tau_0)`$.
2. *One frame field.* For $`R\le r\le2R`$ the frame $`i+2`$ is off near the cone of $`x_i`$, so every active frame controls $`i`$. With $`X=\sqrt{\Psi_j}`$, $`Y=\sqrt{\rho_j}`$, Lemma 5 and the bounds in the proof of Lemma 6 give
   $`-V_j\cdot n_i\ge\tfrac12\kappa DX^2+\nu Y^2`$ and $`|V_j|\le aX+eY`$.
   - Every cusp is at distance at least $`R-\Delta`$ from $`x`$, and $`x-x_j=\alpha p_{j-1}+\beta p_j+y_\perp`$ has norm at most $`\sqrt2P|P_j|+BY`$. So either $`Y\ge Y_0`$ or $`|P_j|\ge s(R-\Delta)/(\sqrt2P)`$.
   - In the second case let $`\ell`$ be the largest of $`\ell_1,\ell_2,\ell_3`$ and 0 at $`P_j`$. Then $`|\alpha|,|\beta|\le1+2\ell`$, so $`|P_j|\le\sqrt2(1+2\ell)`$ and $`\ell\ge\ell_*`$. Since $`\phi(t)=t^3/3`$ on $`[0,1]`$ and $`\phi(t)\ge t^2/3`$ beyond, $`X\ge X_0`$.
   - If $`X\ge X_0`$, the quotient is at least $`\kappa DX/(4a)`$ where $`aX\ge eY`$, and at least $`\nu Y/(2e)\ge\nu aX/(2e^2)`$ where $`eY\ge aX`$. If $`Y\ge Y_0`$, it is at least $`\nu Y/(2e)`$ where $`eY\ge aX`$, and at least $`\kappa DX/(4a)\ge\kappa DeY/(4a^2)`$ where $`aX\ge eY`$.
3. *The sum.* $`V=(1-g)\sum_jm_jV_j+gV_{\rm out}`$ with coefficients $`\ge0`$. Add the inequalities, and use the triangle inequality for $`|V|`$. Both sides are linear in $`V`$, so the shrunk field has the same constant. $`\blacksquare`$

- *In $`\mathbb R^{1,3+k}`$* the proof is the same with $`\hat\rho_j`$ in place of $`\rho_j`$, since $`|\hat y_\perp|\le B\sqrt{\hat\rho_j}`$ ($`B\ge1`$).
- *Values.* With $`s=0.7`$: $`c_{\rm out}\ge0.0043`$ at the default square, and at least 0.0061, 0.0061 and 0.0031 at $`T=0.6`$, 1.7 and 4 and at their reflections (`feynman_contour.outer_margin`). In interval arithmetic $`c_{\rm out}\ge4.9\times10^{-4}`$ for every square with
  $`0.023\le T\le43`$, with the contour's constants chosen square by square (`certificate_iv.outer_margin`, 200 boxes).
- *Test* (criteria first): at seven squares, 40 000 cone points each in four dimensions and 20 000 in five, $`r`$ from $`R`$ to 400. The smallest ratio sampled is 2.74; a local search by an internal review (review 56) finds 2.66, and 0.54 for a single frame field against $`c_{\rm in}=0.0032`$. So the bound is far from sharp. For $`r<1.2`$ the ratio falls below the bound, as it must.
- Until 31 December 2026 $`c_{\rm out}`$ was a numerical estimate only. An internal review of the chain identity asked for this bound (review 55), and review 56 re-derived every step of its proof.

*Without the cutoff.*

- On $`L_3`$, $`n_3=\lambda p_1`$, so $`V\cdot p_1=V\cdot n_3/\lambda`$,
  and (M) asks $`|h|\le\lambda w/(2h_0)`$, up to a factor $`1+O(\theta)`$.
- With $`c=1`$, near $`x_3`$ the zero of $`x_{03}^2`$ on the line through
  a point near $`L_3`$ is far away, so $`|h|\approx h_0`$. The condition
  then fails for $`\lambda<2h_0^2/w\approx4\times10^{-11}`$.
- There is then a genuine zero. `contour_homology.cusp_line_probe` (80
  digits) finds one at $`x=x_3+10^{-12}p_1+\mu\bar p+z\,e`$, with
  $`\mu=6.9\times10^{-25}`$, $`z=3.6\times10^{-13}`$ and $`t=\tfrac12`$.
  There the displaced $`x_{03}^2`$ is $`2\times10^{-66}`$, which is
  $`10^{-41}`$ of the size of its terms, and the point is on the wrong
  side.
- The float64 surveys could not see it, since the invariants there are
  of order $`10^{-25}`$.
- With $`c`$, $`|h|\le h_0\lambda|p_1|/\delta_1`$ near $`x_3`$, and the
  condition on $`L_3`$ becomes $`\delta_1\ge2h_0^2|p_1|/w`$.

*Proof of (a).*

- *Step (1).* At each point the chain stays in the family $`x+i\lambda V`$,
  $`0<\lambda\le1`$. The argument of Proposition 6 (1),(3) of
  GATE_6_CONTOUR applies with $`V`$ replaced by $`\lambda V`$: every
  condition it uses is monotone in $`\lambda`$. The shrink factor is
  Lipschitz.
- *Step (2).* At a zero of the real part, $`x_{0i}^2=U_t^2`$, so
  $`|x_{0i}^2|\le(1-t)K_i`$.
  - If $`h\,a_i\le0`$, both terms of the imaginary part are $`\le0`$.
    Both vanish only if $`V=0`$ and $`h\,a_i=0`$. Then $`U_t^2=0`$, so the
    point is on the cone with $`s_i=0`$. There $`h\,a_i=0`$ only on the
    edges ($`g=0`$) and on $`L_i`$ ($`a_i=0`$), where $`V\neq0`$.
  - If $`h\,a_i>0`$, the point is in $`N_i`$, and by Lemmas H1 and H2

    ```math
    \operatorname{Im}\le-2(1-t)\,b_i+t\,\frac{h_0}{w}(1-t)K_i\le-(1-t)\,b_i<0 .
    ```
- *$`t=1`$.* Here $`U_1^2=0`$, so a zero lies on the cone with
  $`s_i=0`$, where $`h\,a_i<0`$ except on the edges and on $`L_i`$.
  $`\blacksquare`$

**Lemma H3 (Stokes at fixed $`\varepsilon`$).** For every
$`\varepsilon>0`$, the form with $`x_{0i}^2-i\varepsilon`$ has the same
integral over $`\Sigma`$ as over $`\Sigma_1`$.

*Proof.*

- *No zero.* By the proof of (a), at every zero of the real part of a
  displaced invariant on the chain swept by steps 1 and 2, the imaginary
  part is $`\le0`$. So after subtracting $`i\varepsilon`$ nothing vanishes,
  on the edges and the three lines included.
- *Holomorphic and bounded.* The form is holomorphic on a neighbourhood
  of the swept chain. On bounded parts of it the form is bounded. This
  includes the limit points on the lines, where $`h`$ jumps: there
  $`a_i=0`$ and the imaginary part is $`-2(1-t)b_i-\varepsilon`$.
- *The weight stays in its strip.* The argument of each invariant stays
  in $`[-\pi-e',e']`$ with $`e'\le e+\arctan(2h_0/w)`$. This follows from
  (D) for $`\tilde V`$ and from Lemma H1(3) for the null part. Where
  $`h\,a_i>0`$ the positive imaginary part is at most
  $`(h_0/w)|x_{0i}^2|`$; where $`|x_{0i}^2|<2|U_t^2|`$, (M) keeps it
  $`\le0`$.

Stokes' theorem on $`|x|\le\varrho_0`$ leaves these boundary pieces:

- *The side at $`\varrho_0`$.* As in Theorems 13.3 and 13.4. The
  transport vector $`\partial_tU_t=W-\tilde V`$ is bounded, which is
  better than $`|V|\sim\varrho_0`$ there. The side is
  $`O(\varrho_0^{2\eta-1})`$ up to logarithms, and
  $`O(\varrho_0^{2\eta-1+2|\operatorname{Re}p|})`$ for $`F=z^p`$.
- *The face $`m=\varepsilon'`$ in non-integer dimension.* As in Theorem
  13.3. $`W`$ has no component in the extra dimensions.
- *Tubes of radius $`\delta`$ around $`L_{12}`$, $`L_3`$, $`L_4`$,* where
  $`h`$ is discontinuous.
  - $`W`$ has rank one. So in the pulled-back form at most one tangential
    derivative of $`h`$ appears, multiplied by $`p_1`$, and the other
    columns contribute their components off $`p_1`$.
  - The contribution of the tube is therefore
    $`O(\delta^2+\delta\,v_{\max}\int|\partial_\theta h|)`$.
  - $`h`$ is homogeneous of degree 0 in the parabolic scaling near the
    line, and it changes by $`O(h_0)`$ across a sector of width
    $`O(\delta)`$. So the angular integral of $`|\partial_\theta h|`$ is
    $`O(h_0)`$, and the contribution is $`O(\delta)`$.
- *The edges.* At fixed $`\varepsilon`$ they need no tube.
  $`\blacksquare`$

**Lemma H4 (the end chain).** On $`\Sigma_1`$ the form at
$`\varepsilon=0`$ is absolutely integrable. For
$`0<\varepsilon\le\varepsilon_0`$ it is bounded by a function independent
of $`\varepsilon`$. For $`F=z^p`$ that function is a constant times its
modulus at $`\varepsilon=0`$. For $`F=f(\log z)`$ it is
$`C\big(1+\sum_i|\log|x_{0i}^2||\big)^q/\prod_i|x_{0i}^2|`$ at
$`\varepsilon=0`$, which is what the integrability below bounds.

*Proof.* On $`\Sigma_1`$, $`x_{0i}^2=X_i+i\,h\,a_i`$ exactly, where
$`X_i`$ is the real invariant.

*Domination.*

- If $`h\,a_i\le0`$, then $`|X_i+i(ha_i-\varepsilon)|\ge|X_i+iha_i|`$.
- If $`h\,a_i>0`$, then $`0<h\,a_i\le(h_0/w)|X_i|`$ by Lemma H1, so
  $`|X_i+i(ha_i-\varepsilon)|\ge|X_i|\ge|X_i+iha_i|/(1+h_0/w)`$.
- $`|\log|x_{0i}^2-i\varepsilon||\le|\log|x_{0i}^2||+C`$, and the
  arguments stay in the strip (Lemma H3).

*Integrability.* Put $`m_i=|h\,a_i|`$, so that
$`|x_{0i}^2|\ge(|X_i|+m_i)/\sqrt2`$ on $`\Sigma_1`$.

In a frame where $`X_i=q_i-\rho`$, write $`M_i=\max(\rho,|q_i|)`$, and
call $`\{|X_i|\le|q_i|/2\}`$ the *shell* of the cone of $`x_i`$. Off the
shell $`|X_i|\ge M_i/4`$, so there $`|x_{0i}^2|\ge M_i/(4\sqrt2)`$. That
is the form of lower bound that GATE_6_CONTOUR section 10 integrates for
$`\Sigma`$, with $`\nu/2`$ in place of $`1/(4\sqrt2)`$.

Two identities are used throughout. For two cusps $`x_j`$, $`x_k`$, let
$`\ell_k=X_k-X_j`$ (linear in $`x`$) and
$`c_k=a_k-a_j=2p_1\cdot(x_j-x_k)`$ (a constant). Then

```math
s_k=-\frac{X_j+\ell_k}{a_k},\qquad (s_j-s_k)\,a_j=\ell_k+c_k\,s_k .
```

For adjacent cusps, in the frame of $`x_j`$, $`\ell_{j-1}=\beta D`$ and
$`\ell_{j+1}=-\alpha D`$.

*Separation.* Orient $`p_1`$ to the future. At a zero,
$`n_i=x+s_ip_1-x_i`$ is null and $`a_i=2p_1\cdot n_i`$, so $`a_i>0`$
exactly on the future nappe.

- Suppose a future-nappe zero $`s_k`$ (of $`x_k`$) lay at or before a
  past-nappe zero $`s_i`$ (of $`x_i`$). Then
  $`x_k\le x+s_kp_1\le x+s_ip_1\le x_i`$ causally.
- That is impossible across a spacelike diagonal. Across an edge it
  forces all three steps onto the edge, and for $`i=k`$ it forces
  $`x\in L_i`$.
- So every zero that needs $`h>0`$ lies before every zero that needs
  $`h<0`$, strictly unless the line meets an edge. This proves the
  sign pattern of the proof of (a), which was surveyed before.
- Hence, for any zero $`s_k`$, the sign change lies at distance at
  least half the distance from $`s_k`$ to the *nearest* zero of the
  other group.

1. *Compact sets away from the edges, the cusps and the lines.*
   - There $`h`$ is continuous.
   - $`x_{0i}^2`$ vanishes on neither chain (Proposition 6(3) for
     $`\Sigma`$, part (a) for $`\Sigma_1`$).
   - So each $`|x_{0i}^2(\Sigma_1)|`$ is bounded below there, and the
     majorant of the integrand on $`\Sigma_1`$ is bounded. On a compact
     set that is enough.
2. *Strips around an edge, outside the cusp balls.*
   - *A closing edge $`(j,k)`$.* Take $`x`$ on the shell of the cone of
     $`x_k`$; the other cone is the same.
     - Along the edge, away from its ends, $`|a_j|`$ and $`|a_k|`$ are
       bounded below, and the other two zeros are at distance of order 1.
       So the gap is $`g=|s_j-s_k|`$.
     - By the identity, $`|\ell_k|\le|a_j|g+|c_k||s_k|`$. So either
       $`|s_k|\ge|\ell_k|/(2|c_k|)`$, and then
       $`|X_k|=|a_k||s_k|\ge|a_k||\ell_k|/(2|c_k|)`$; or
       $`g\ge|\ell_k|/(2|a_j|)`$.
     - In the second case, if $`|s_k|\ge g/4`$ then $`|X_k|\ge|a_k|g/4`$.
       Otherwise the sign change lies at distance at least $`g/4`$ from
       $`x`$, and $`|h|\ge h_0\min(1,r_c/\delta_1)\tanh(g/(4w))`$ (the
       cutoff is at least $`r_c/\delta_1`$ outside the cusp balls).
     - In every case $`|x_{0k}^2|\ge c\,|\ell_k|`$, with $`c>0`$
       depending only on the strip.
     - On the shell, $`q_k=\ell_k(1-\beta)`$ (or $`(1+\alpha)`$), with the
       factor bounded away from 0 away from the far end. So $`|\ell_k|`$
       is comparable to $`M_k`$.
     - These are the bounds of GATE_6_CONTOUR Lemma 7 with $`\nu`$
       replaced by a constant, so Lemma 8 gives the strip integral.
   - *The edge $`(1,2)`$.* Here $`a_1=a_2=\beta s`$ in the frame of
     $`x_2`$, and $`s_1=s_2-1`$ exactly, so the two zeros need the same
     sign. Take $`x=x_2+\alpha p_1+\dots`$ with $`\alpha\in(-1,0)`$, on
     the shell of the cone of $`x_2`$.
     - On this shell $`q_2=\alpha\beta s>0`$, so $`\beta>0`$; the
       $`\beta<0`$ side is the shell of the cone of $`x_1`$.
     - Then $`a_1=a_2=\beta s<0`$ and $`a_4<0`$ need $`h>0`$, while $`a_3`$
       needs $`h<0`$. Also $`|s_2|\le|\alpha|/2`$, the zero of $`x_{03}^2`$
       is at $`|\alpha|+o(1)`$, and that of $`x_{04}^2`$ is at
       $`|\alpha|-1+o(1)`$.
     - So $`s_*`$ lies between $`\max(s_2,s_4)\le|\alpha|/2`$ and
       $`s_3\approx|\alpha|`$, at distance at least $`|\alpha|/4`$ from
       $`x`$; numerically the smallest $`|s_*|/|\alpha|`$ is 0.250.
     - Hence $`|h|\ge h_0\min(1,r_c/\delta_1)\tanh(|\alpha|/(4w))`$, and
       $`m_2\ge c|\beta|\ge c'M_2`$.
     - The cone of $`x_1`$ is the same, with $`1+\alpha`$ in place of
       $`|\alpha|`$.
3. *Balls of radius $`r_c`$ around the cusps.* Take $`r_c\le\delta_1`$
   small enough that:
   - (i) $`|\alpha|,|\beta|\le1/20`$;
   - (ii) $`|a_j|\le|c_k|/20`$ for the adjacent $`k`$;
   - (iii) $`g_j\le w/2`$ (defined below), and $`|s_k|\le1/8`$ for the
     adjacent cones;
   - (iv) the zero of the cone not through $`x_j`$ lies at distance at
     least $`3/4`$.

   At $`x_j`$ itself that zero is at distance exactly 1, and $`g_j=0`$,
   $`s_k=0`$. So all four are open conditions that hold at $`x_j`$, and
   such an $`r_c`$ exists. Then $`c(x)=d/\delta_1`$ with $`d=|x-x_j|`$.
   Put $`\epsilon_h=h_0/(\delta_1w)`$. Let $`g_j=\min_k|\ell_k|/|a_k|`$, over
   the adjacent cones $`x_k`$ across a closing edge: both at $`x_3`$ and
   $`x_4`$; the cone of $`x_3`$ at $`x_2`$; that of $`x_4`$ at $`x_1`$.
   - *Own cone, on its shell:*
     $`|x_{0j}^2(\Sigma_1)|\ge\tfrac1{16\sqrt2}(|X_j|+\epsilon_h\,d\,|a_j|\,g_j)`$.
     - If the partners need the same sign as $`x_{0j}^2`$: at $`x_3`$ and
       $`x_4`$ all four zeros then need one sign ($`a_1=a_2`$, and the two
       $`c_k`$ have one sign since $`s,t<0`$), so $`|h|=h_0d/\delta_1`$.
       At $`x_1`$ and $`x_2`$ the other group is the far zero, and the
       sign change lies at distance at least $`(3/4-1/8)/2>1/4`$. So
       $`|h|\ge0.76\,h_0d/\delta_1\ge\epsilon_h\,d\,g_j`$, since
       $`g_j\le w/2`$.
     - Otherwise, if $`|s_j|>g_j/8`$, then
       $`|X_j|=|a_j||s_j|\ge|a_j|g_j/8\ge\epsilon_h\,d\,|a_j|g_j/8`$.
     - If $`|s_j|\le g_j/8`$, the identity gives
       $`|s_k-s_j|\ge|\ell_k|/|a_k|-|s_j||c_k|/|a_k|\ge\tfrac34g_j`$ for
       each partner. The far zero lies at distance at least
       $`3/4-g_j/8`$ from $`s_j`$, and the $`(1,2)`$ partner of $`s_j`$ is
       in its own group. So, by the separation above, the sign change
       lies at distance at least $`\tfrac38g_j-\tfrac18g_j=g_j/4`$ from
       $`x`$, and
       $`|h|\ge h_0\tfrac d{\delta_1}\tanh\tfrac{g_j}{4w}\ge0.19\,\epsilon_h\,d\,g_j`$.
   - *Adjacent cone across a closing edge, on its shell:*
     $`|x_{0k}^2(\Sigma_1)|\ge c_{\rm adj}M_k`$.
     - If $`s_j`$ needs the sign of $`s_k`$, the other group lies at
       distance at least $`3/4`$ (at $`x_3`$, $`x_4`$ it is empty), and
       $`|h|\ge0.76\,h_0d/\delta_1`$.
     - Otherwise the nearest zero of the other group to $`s_k`$ is
       $`s_j`$, or lies at distance at least $`3/4`$; the $`(1,2)`$
       partner of $`s_j`$ lies beyond $`s_j`$.
     - On the shell $`|c_ks_k|\le0.56|\ell_k|`$, so the identity gives
       $`|s_j-s_k|\ge0.44|\ell_k|/|a_j|`$. The sign change lies at
       distance at least $`\min(0.19|\ell_k|/|a_j|,1/8)`$ from $`x`$.
     - With $`|a_j|\le C_ad`$ and $`|\ell_k|\le|D|d/c_F`$, this gives
       $`|h|\ge\kappa\,(h_0/\delta_1)|\ell_k|`$, with
       $`\kappa=\min(0.76c_F/|D|,0.14/(wC_a))`$.
     - Also $`|\ell_k|\ge M_k/1.6`$. So $`c_{\rm adj}`$ is small but
       fixed: about $`6\times10^{-6}`$ at $`x_2`$ and $`x_3`$, and
       $`1.6\times10^{-5}`$ at $`x_1`$ and $`x_4`$, for the default
       square.
   - *Partner across the edge $`(1,2)`$*, at $`x_1`$ and $`x_2`$.
     - It has the same $`a`$ as the own cone, and on its shell the sign
       change is near $`s=\mp1`$, where the far cone meets the partner's
       cone (at $`x_1`$, resp. $`x_2`$): at distance at least 1/4.
     - So $`|h|\ge0.76\,h_0d/\delta_1`$, and
       $`|x_{0k}^2(\Sigma_1)|\ge c\,(|X_k|+(h_0/\delta_1)\,d\,M_k)`$.
   - *The integral.*
     - For $`|\alpha|,|\beta|<1/4`$ the own shell is disjoint from the
       shells of the other two cones through $`x_j`$, since
       $`|q_{j\pm1}|>3|q_j|`$. Those two shells can overlap (the cones of
       $`x_2`$ and $`x_4`$ meet through $`x_3`$, for instance).
     - A loss against $`M_i`$ occurs only on the own shell and, at $`x_1`$
       and $`x_2`$, on the shell of the $`(1,2)`$ partner, and these two
       are disjoint. So at each point at most one factor loses.
     - Off a losing shell the integrand is at most $`C\prod_iM_i^{-1}`$.
       That is dominated by $`C/(\rho\max(\rho,|\alpha|)\max(\rho,|\beta|))`$,
       which Lemma 8 integrates.
     - On the own shell,
       $`\int\rho^\eta d\rho/(|q_j-\rho|+m)\le C|q_j|^\eta(1+\log(|q_j|/m))`$
       with $`m=\epsilon_h d|a_j|g_j/(16\sqrt2)`$.
     - $`m`$ depends on $`\rho`$ through $`a_j=A+B\sqrt\rho\cos\varphi`$.
       Since $`\epsilon_h d\,g_j|B|/\sqrt q\ll1`$ on the shell,
       $`|q-\rho|+m(\rho)\ge(|q-\rho|+m(q))/2`$, so $`m`$ may be frozen at
       $`\rho=q`$.
     - $`g_j\ge c\min(|\alpha|,|\beta|)`$ (or $`c|\alpha|`$, $`c|\beta|`$
       at $`x_2`$, $`x_1`$) and $`d\ge c\max(|\alpha|,|\beta|)`$, so
       $`|q_j|/m\le C/(\epsilon_h|a_j|)`$.
     - At $`x_3`$ and $`x_4`$,
       $`a_j=2\alpha\,p_1\cdot p_{j-1}+2\beta\,p_1\cdot p_j+2p_1\cdot y`$
       is $`A+B\cos\varphi`$ in the angle of $`y`$. On the shell
       $`|A|\ge c\max(|\alpha|,|\beta|)`$, since $`\alpha\beta D>0`$ makes
       the two terms of $`A`$ of one sign.
     - $`\int_0^{2\pi}\log(1/|A+B\cos\varphi|)\,d\varphi\le2\pi\log(2/\max(|A|,|B|))`$,
       and likewise
       $`\int\log^q(1/|A+B\cos\varphi|)\,d\varphi\le C(1+\log(1/\max(|A|,|B|)))^q`$
       for the logarithmic weights. So the angular mean of the logarithm
       is at most $`C+\log(1/d)`$. The weight $`\sin^{2\eta}`$ of the
       extra transverse directions is at most 1.
     - At $`x_2`$, $`a_2=\beta s`$, and at $`x_1`$, $`a_1=\alpha t`$: the
       coordinate across $`(1,2)`$ times $`D_j`$. The logarithm is
       $`\log(1/|\beta|)`$, resp. $`\log(1/|\alpha|)`$. The partner's
       shell gives $`\log(\delta_1/(h_0d))`$.
     - On the own shell what remains is
       $`\int|\alpha\beta|^{\eta-1}(C+\log(1/d)+\log(1/|\alpha\beta|))\,d\alpha\,d\beta`$.
       On the partner's shell it is
       $`\int|\beta|^{\eta-1}\max(|\alpha|,|\beta|)^{-1}(\dots)`$.
       Both are finite for $`\eta>0`$.
     - For $`F=z^p`$, $`\sigma=\operatorname{Re}p`$, the losing factor
       carries the power $`1\pm\sigma`$. Its shell integral is
       $`C|q|^{\eta-|\sigma|}(|q|/m)^{|\sigma|}`$, and the neighbours
       with powers $`1-|\sigma|`$ give $`|\alpha\beta|^{|\sigma|-1}`$.
     - The extra factor is $`(\epsilon_h|a_j|)^{-|\sigma|}`$, and
       $`\int|A+B\cos\varphi|^{-|\sigma|}d\varphi\le C\max(|A|,|B|)^{-|\sigma|}`$
       for $`|\sigma|<1/2`$. On the partner's shell what remains is
       $`\int|\beta|^{\eta-|\sigma|-1}d\beta`$. That needs
       $`|\sigma|<\eta`$, which Theorem 13.4 assumes.
4. *Near the lines, outside the cusp balls.*
   - Take a point $`x_i+\lambda p_1`$ of $`L_i`$, with $`\lambda`$ in a
     compact set avoiding the cusps. For $`L_{12}`$ these are the
     prolongations beyond $`x_1`$ and $`x_2`$; the edge $`(1,2)`$ is part
     2.
   - Use $`\mu=a_i`$ and the transverse $`z`$, so that
     $`X_i=\lambda\mu-|z|^2`$.
   - The zeros of the other cones lie at distance at least $`c_0>0`$.
     The exceptions are the zero of $`x_{01}^2`$ near $`x_3-p_1\in L_3`$
     and that of $`x_{02}^2`$ near $`x_4+p_1\in L_4`$. Those need the sign
     of the zeros at distance 1 and do not move $`s_*`$, and there
     $`|x_{01}^2|`$, resp. $`|x_{02}^2|`$, is at least $`c\,h_0`$.
   - The zero $`s_i`$ itself can lie anywhere.
     - If it needs the sign of the others, then $`|s_*|\ge c_0/2`$ or
       $`h=\pm h_0c(x)`$.
     - Otherwise $`s_*=(s_i+s_k)/2`$, with $`s_k`$ the nearest other
       zero, and $`h`$ does vanish: near $`L_3`$ for $`\lambda>0`$ and
       near $`L_4`$ for $`\lambda<0`$, on $`|z|^2\simeq2\lambda\mu`$ (a
       review found the sign change at $`|z|^2/(\lambda\mu)=1.99994`$).
       Then either $`|s_*|\ge c_0/4`$ and
       $`|h|\ge h_0\min(1,r_c/\delta_1)\tanh(c_0/(4w))`$, or
       $`|s_i|\ge|s_k|-2|s_*|\ge c_0/2`$ and
       $`|X_i|=|\mu||s_i|\ge c_0|\mu|/2`$.
   - In both cases
     $`|x_{0i}^2|\ge c\,(|\lambda\mu-|z|^2|+h_0|\mu|)`$. On $`L_{12}`$,
     $`|s_*|\ge\min(|\lambda|,|\lambda-1|)`$ directly.
   - The $`\mu`$-integral is at most
     $`C\lambda^{-1}(1+\log(1/|z|))`$, and $`\int|z|^{1+2\eta}\log(1/|z|)\,d|z|`$
     is finite.
   - On $`L_{12}`$ the two zeros $`|z|^2/\lambda`$ and
     $`|z|^2/(\lambda-1)`$ are $`|z|^2/|\lambda(\lambda-1)|`$ apart, with
     widths of order $`h_0|z|^2/\lambda^2`$. The $`\mu`$-integral is
     $`O(|z|^{-2}\log(1/h_0))`$, and $`\int|z|^{2\eta-1}d|z|`$ is finite.
5. *Infinity.* Let $`A_0=\max_k|2p_1\cdot x_k|`$.
   - *Outside the slab $`|2p_1\cdot x|\le2A_0`$.* All $`a_k`$ have the sign
     of $`p_1\cdot x`$, so all zeros need the same sign. Since
     $`c(x)=1`$ there, $`h=\pm h_0`$. So $`m_i=h_0|a_i|\ge h_0A_0`$, and
     $`|x_{0i}^2(\Sigma_1)|\ge c\,|X_i-i\varepsilon_1|`$ with
     $`\varepsilon_1=h_0A_0`$.
     - The integrand is therefore dominated by that of
       $`I_{\varepsilon_1}`$, which is absolutely integrable by Lemma
       13.1′. For $`F=z^p`$ the exponents $`-1\mp\sigma`$ are negative.
       The logarithms agree up to $`\log(2+|x|)`$, which the margin
       $`1-2\eta`$ of Lemma 13.1′ absorbs.
   - *In the slab, at large $`|x|`$.* A point near the cone of $`x_i`$
     has $`|a_i|\le3A_0`$, so it lies within $`O(\sqrt{\lambda A_0})`$ of
     $`L_i`$, where $`\lambda`$ is its coordinate along $`L_i`$.
     - The other zeros are at distance of order $`\lambda`$, and the case
       split of part 4 gives the same lower bound.
     - The other invariants are of order $`\lambda`$, and $`|z|`$ ranges
       up to $`\sqrt{\lambda A_0}`$. The net powers are
       $`\lambda^{-3+\eta}`$ ($`\lambda^{-2+\eta}`$ on $`L_{12}`$), and
       the $`\lambda`$ integral converges.
     - Where all $`|X_k|\ge c\max(|\lambda|,|z|^2)`$, the integrand is at
       most $`C\max(|\lambda|,|z|^2)^{-4}`$ times logarithms, and
       $`\int d\lambda\,d\mu\,|z|^{1+2\eta}d|z|\,\max(|\lambda|,|z|^2)^{-4}`$
       converges. $`\blacksquare`$

Numerically the three local bounds of part 3 hold with much larger
constants than the proof's (`contour_homology.h4_local_bounds`, and a
review's sampling exactly on the cones, near the edge directions and
$`L_j`$):

| Cone | Smallest ratio on the sampled points | Constant in the proof |
|---|---|---|
| Own cone | 0.45 | $`1/(16\sqrt2)\approx0.044`$ |
| Adjacent cone | $`2.9\times10^{-4}`$ | $`6\times10^{-6}`$ to $`1.6\times10^{-5}`$ |
| Partner across $`(1,2)`$ | 0.707 ($`1/\sqrt2`$ wherever $`|X_k|=m_k`$) | of order $`h_0/\delta_1`$ times $`d`$ |

*Proof of (b).*

1. By Lemma H3, for every $`\varepsilon>0`$ the form has the same
   integral over $`\Sigma`$ as over $`\Sigma_1`$.
2. As $`\varepsilon\to0`$, the left side tends to the integral over
   $`\Sigma`$ at $`\varepsilon=0`$, by the dominated convergence of
   Theorem 13.3 (Theorem 13.4 for $`F=z^p`$). The right side tends to the integral over $`\Sigma_1`$,
   by Lemma H4.
3. $`\Sigma_1`$ is a product over the base. By Fubini (Lemma H4), its
   integral is $`\int d(\beta,y_\perp)`$ of the slice integrals along
   $`\alpha+ih(\alpha)`$.
4. At every base point other than the three special ones, Cauchy's
   theorem in $`\alpha`$ turns that slice into the keyhole slice. This is
   step (3): the closing passes through no zero, and the arc at infinity
   carries nothing.
5. The base integral of $`K`$ converges absolutely, by the majorant of
   the continuation lemma (Theorem 13.2).

So the integrals over $`\Sigma`$, $`\Sigma_1`$ and $`K`$ are equal.

As chains, three statements are proved; "faces of period zero" means
exactly these.

- For each $`\varepsilon>0`$, steps 1 and 2 sweep a chain in the
  complement of $`\{\prod_i(x_{0i}^2-i\varepsilon)=0\}`$. Its boundary is
  $`\Sigma-\Sigma_1`$ plus the side at infinity, the face
  $`m=\varepsilon'`$, and faces over $`L_{12}`$, $`L_3`$, $`L_4`$ of rank
  one in the angular directions; all their integrals tend to zero
  (Lemma H3).
- Over the base minus three points, step 3 is a homology from each slice
  of $`\Sigma_1`$ to the slice of $`K`$, in the complement of the zeros.
- At $`\varepsilon=0`$ the swept chain meets the polar divisor on the
  edges and, at $`t=1`$, along the three lines ($`x_i+\mathbb Cp_1`$ lies
  in the cone of $`x_i`$). There the equality of the integrals was
  proved by the limit $`\varepsilon\to0`$. *Without the regulator*
  below gives the step from $`\Sigma`$ to $`\Sigma_1`$ at
  $`\varepsilon=0`$, with tubes cut out. The step from $`\Sigma_1`$ to
  $`K`$ stays slice by slice. $`\blacksquare`$

*Without the regulator.* The step from $`\Sigma`$ to $`\Sigma_1`$ can
also be made at $`\varepsilon=0`$ directly. Apply Stokes' theorem to the
chain swept by steps 1 and 2, with small tubes cut out where it meets
the polar divisor. Two uniform bounds, one for each step (Lemmas H5 and
H5′), give one integrable majorant for the whole family. The integrals
over the tube faces then tend to zero along suitable sequences of radii.

*(M) with a factor 2, and what replaces it on the right side.* On
$`\{|x_{0i}^2|\le2K_i\}`$, (M) holds with a factor 2,
$`(h_0/w)K_i\le b_i/2`$, on the wrong side ($`h\,a_i>0`$). On the right
side ($`h\,a_i\le0`$) it is false next to the lines of the closing edges
beyond $`x_3`$ and $`x_4`$ (below), and Lemma H2″ takes its place wherever
$`a_i`$ is not small. This uses the hypothesis
$`\delta_1>\max(4,\,96C_1/\min_j|D_j|)\,h_0^2|p_1|/w`$ of Proposition H.
The proof of Lemma H2 uses the side only at the closing edges and in its
cusp case.

*The wrong side, uniformly in $`d`$.* Let $`h\,a_i>0`$ and $`|x_{0i}^2|\le2K_i`$, with $`d`$, $`c`$ and $`C_p`$ as in the next paragraph.
- Where $`|a_i|\ge c\min(1,d)`$: by Lemma H1(3), $`|h\,a_i|\le(h_0/w)|x_{0i}^2|\le2(h_0/w)K_i`$. So $`2|h||\tilde V\cdot p_1|\le2C_p|h\,a_i|\le4(h_0/w)C_pK_i`$, hence
  $`K_i\le\theta b_i/\big(1-4(h_0/w)C_p\big)`$. That gives $`(h_0/w)K_i\le b_i/2`$ as soon as $`(h_0/w)C_p\le\tfrac18`$ and $`(h_0/w)\theta\le\tfrac14`$.
- Where $`|a_i|<c\min(1,d)`$, the argument of (ii) below does not use the side.

*The two cases on the right side.* Let $`d`$ be the distance to the nearest
cusp, and take $`c=0.99\min_{k=2,3,4}2|p_1\cdot p_k|/|p_k|`$. In the inner zone, on the right side with $`|x_{0i}^2|\le2K_i`$:
- (i) *Where $`|a_i|\ge c\min(1,d)`$*, Lemma H2″ applies. $`V`$ is Lipschitz with a
  constant $`\Lambda`$ (condition (E) of GATE_6_CONTOUR) and vanishes at the cusps, so
  $`|\tilde V\cdot p_1|\le|p_1|\min(\Lambda d,v_{\max})\le C_p|a_i|`$ with
  $`C_p=|p_1|\max(\Lambda,v_{\max})/c`$. And $`|\tilde V^2|\le\theta b_i`$ is Lemma 6 there.
  This case contains the closing edges and their lines beyond the cusps, where
  $`a_j=2\lambda\,p_1\cdot p_k`$ at $`x_j+\lambda p_k`$, and there the cones of the neighbours, whose $`a`$ is bounded below.
- (ii) *Where $`|a_i|<c\min(1,d)`$*, (M) holds with the factor 2.
  - If $`B\ge4Eh^2`$, this is (M″).
  - If not, then in a ball around $`x_j`$, $`B<4Eh_0^2d^2/\delta_1^2`$. So $`\rho_j`$, $`K_i\le\theta B+2|h||p_1|\sqrt{\theta B}`$ and
    $`|\alpha\beta D_j|\le\rho_j+2K_i`$ are at most small multiples of $`d^2`$ that do not depend on $`d`$ (for the default contour $`\rho_j<8\times10^{-15}d^2`$ and $`K_i<10^{-16}d^2`$). So $`x`$ lies next to one of the two frame lines through
    $`x_j`$. The cones of the neighbours across a closing edge do not occur, since their $`|a_i|`$ is bounded below in the ball. Outside the balls and the strips $`B\ge4Eh_0^2`$; in the strips of the closing edges the points with $`B<4Eh_0^2`$ have $`|a_i|\ge c\min(1,d)`$. By (i) it is not the line of a closing edge. So it is $`L_{12}`$ at $`x_1`$ or $`x_2`$, or,
    away from the cusps, the edge $`(1,2)`$. There the frames that are on contain $`p_1`$, and
    (M′) holds frame by frame with the factor 2, as in the proof of Lemma H2. ((M″) fails on $`L_{12}`$ for small $`d`$.)
  - At $`x_3`$ and $`x_4`$, next to $`L_3`$ and $`L_4`$, $`\rho_j\ge c'd^2`$, and the cutoff bound $`|h|\le h_0d/\delta_1`$ gives (M″).

In the blend and outer zones (M) holds with the factor 2 by Lemma H2′.

**Lemma H2″ (the right side without (M)).** Let $`b_i\ge0`$, $`h\,a_i\le0`$,
$`|\tilde V^2|\le\theta b_i`$ and $`|\tilde V\cdot p_1|\le C_p|a_i|`$. Then, for
$`0\le t\le1`$,

```math
|x_{0i}^2(x+iU_t)|\ \ge\ \frac{\min\big(|x_{0i}^2(x+iU_0)|,\,|x_{0i}^2(x+iU_1)|\big)}{2+\theta+2C_p},\qquad
|x_{0i}^2(x+iU_t)|\ \ge\ \frac{\max\big(|x_{0i}^2|,\,2(1-t)b_i\big)}{1+\theta/2+2C_p}.
```

*Proof.* Put $`u=1-t`$, $`X=x_{0i}^2`$, $`I_0=2b_i`$, $`I_1=h\,a_i`$ and $`Q_t=x_{0i}^2(x+iU_t)`$.
- The two terms of $`\operatorname{Im}Q_t=-uI_0+(1-u)I_1`$ have one sign. So $`|\operatorname{Im}Q_t|=uI_0+(1-u)|I_1|`$.
- $`|U_t^2|\le u^2|\tilde V^2|+2u(1-u)|h||\tilde V\cdot p_1|\le\tfrac\theta2uI_0+2C_p(1-u)|I_1|\le(\tfrac\theta2+2C_p)|\operatorname{Im}Q_t|`$.
- So $`|X|\le|\operatorname{Re}Q_t|+|U_t^2|\le(1+\tfrac\theta2+2C_p)|Q_t|`$, and $`uI_0\le|\operatorname{Im}Q_t|`$. This is the second bound.
- At the ends, $`|Q_0|\le|X|+(1+\tfrac\theta2)I_0`$ and $`|Q_1|\le|X|+|I_1|`$. So
  $`\min(|Q_0|,|Q_1|)\le u|Q_0|+(1-u)|Q_1|\le|X|+(1+\tfrac\theta2)|\operatorname{Im}Q_t|\le(2+\theta+2C_p)|Q_t|`$. $`\blacksquare`$

With the proved values of $`\Lambda`$, $`C_p\le0.76`$ at 41 squares with $`\tfrac14\le T\le4`$, and 0.70 for the default contour. On sampled points of case (i) the quotient $`|\tilde V\cdot p_1|/|a_i|`$ is at most $`3\times10^{-6}`$ (review 58).

*In $`D`$ dimensions* (Proposition H at $`\varepsilon=0`$ is used there) the lemma and both cases hold in $`\mathbb R^{1,3+k}`$ with $`\hat X_i`$, $`\hat\rho_j`$ and $`\hat d`$ and the same constants: $`a_i`$ has no extra component, and Lemma 6 and the Lipschitz bound are GATE_6_CONTOUR A.3 and Corollary A.4.

*Correction (31 December 2026).* Earlier versions claimed (M) with the
factor 2 on the right side also next to the closing edges, from Lemma H1(2).
That lemma needs two zeros that ask for opposite signs. Beyond $`x_3`$ and
$`x_4`$ all four ask for one sign, so $`|h|=h_0d/\delta_1`$, while
$`b_j\simeq\kappa|D|d^3/2+\nu\rho`$. At $`\rho\sim d^3`$ the ratio
$`(h_0/w)K_j/b_j`$ then grows like $`d^{-1/2}`$ (in this note $`d`$ is the frame coordinate along the line, not the Euclidean distance): at $`x_3`$, for the default
contour, it is 0.39 at $`d=10^{-16}`$ and $`3.9\times10^3`$ at $`10^{-24}`$; at
$`x_4`$ it is 1.7 and $`1.7\times10^4`$. A smaller $`h_0`$ moves the failure to
smaller $`d`$ and does not remove it. Review 57 found this and proposed the
argument of Lemma H2″; both were then checked with separate code at 120
digits (criteria first): 6 000 points next to the closing edges and their
lines, $`d`$ from $`10^{-30}`$ to $`4\times10^{-3}`$, with $`(h_0/w)K_i/b_i`$ up
to $`5.8\times10^6`$; both bounds hold, with smallest ratio 1. The two cases
were then tested by the same reviewer with the full field at 160 digits:
78 141 points on the right side, $`d`$ from $`10^{-36}`$ to 0.02, four
contours. The factor 2 fails at 2 170 of them, all on the own cone beyond
$`x_3`$ or $`x_4`$, and case (i) covers each.

Review 58, by a reviewer who had no part in this, read the lemma, the two cases and
their uses, found no error in them and asked for the wording above: the short
argument for the wrong side, the value of $`c`$, the sizes in (ii), the dimension, and the
reason for the logarithms in Proposition H at $`\varepsilon=0`$. Its own code at 1 000 bits
found no violation at 132 105 points with $`|x_{0i}^2|\le2K_i`$, $`d`$ from $`10^{-40}`$ to 1. Next to a closing edge the wrong side and
that set do not meet: the smallest $`|x_{0i}^2|/(2K_i)`$ found there is $`1.6\times10^{11}`$. So its registered
count of 300 such points was not reached. Its first run reported 581 violations of Lemma H2″; its time grid had left
$`[0,1]`$, and with the grid clipped there are none.

Only the step at $`\varepsilon=0`$ is concerned (Lemmas H5, H5″ and H7, and
Proposition H at $`\varepsilon=0`$). Proposition H (a) and (b) use (M) only where $`h\,a_i>0`$. Theorem L uses only (a), and
Proposition CH only Theorem L and (b).

*The factor 2 elsewhere.* With $`h_0\theta/w\le1/4`$ (here $`3.7\times10^{-10}`$) and $`4E`$ in
place of $`E`$, the proof of Lemma H2 then gives $`(h_0/w)K_i\le b_i/2`$.

- The lower bound it uses still exceeds the threshold:
  $`B\ge1.2\times10^{-24}\ge4Eh_0^2=4.8\times10^{-25}`$.
- In the cusp case the thresholds become $`8\times10^{-15}d^2`$,
  $`1.2\times10^{-13}d^2`$ and $`4\times10^{-15}d^2`$.
- On $`L_{12}`$ and $`L_3`$ the constants 48 and 2 of the cutoff
  condition double. Proposition H assumes the doubled condition.
- In the blend and outer zones the factor 2 needs
  $`(h_0/w)(v_{\max}+2h_0|p_1|)\le c_{\rm out}/2`$, which holds by
  Lemma H2′ with a large margin.

**Lemma H5 (uniform bound along step 2).** Off the edges, at points
where $`b_i\ge0`$, for $`0\le t\le1`$,

```math
|x_{0i}^2(x+iU_t)|\ \ge\ c_5\,\min\big(|x_{0i}^2(x+iU_0)|,\ |x_{0i}^2(x+iU_1)|\big),\qquad c_5=\frac{h_0}{2w}.
```

Here $`U_0=\sigma V`$: the left end is the shrunk contour
$`\Sigma_\sigma=\{x+i\sigma V\}`$, not $`\Sigma`$.

- The set $`\{b_i\ge0\}`$ contains $`\{|x_{0i}^2|<\delta_0\}`$ in the
  inner and blend zones, and neighbourhoods of the nappes in the outer
  zone.
- Where $`b_i<0`$, $`|x_{0i}^2|\ge\delta_0`$ (inner and blend zones), or
  $`|x_{0i}^2|\ge c|n_i|`$ (outer zone: the cases of the proof of
  GATE_6_CONTOUR Lemma 10(c), with the decomposition given in the proof
  of Lemma H5′). Since $`|U_t|\le v_{\max}+h_0|p_1|`$, there
  $`|x_{0i}^2(x+iU_t)|\ge|x_{0i}^2|/2`$ for every $`t`$, and both ends
  are at most $`C|x_{0i}^2|`$.

*Proof.* Write $`u=1-t`$, $`X=x_{0i}^2`$, $`I_0=2b_i\ge0`$ and
$`I_1=h\,a_i`$.

- Since $`W^2=0`$, $`U_t^2=uA`$ with $`|A|\le K_i`$. So
  $`\operatorname{Re}x_{0i}^2(x+iU_t)=X-uA`$ and
  $`\operatorname{Im}=-uI_0+(1-u)I_1`$.
- At the ends, $`|x_{0i}^2(U_0)|\le|X|+K_i+I_0`$ and
  $`|x_{0i}^2(U_1)|\le|X|+|I_1|`$.

*Where $`|X|>2K_i`$*, $`u|A|<|X|/2`$ for every $`t`$, so
$`|\operatorname{Re}|\ge|X|/2`$.

- *Right side* ($`I_1\le0`$). Here $`|\operatorname{Im}|\ge\min(I_0,|I_1|)`$.
  - If $`I_0\le|I_1|`$, then
    $`|x_{0i}^2(U_t)|\ge\max(|X|/2,I_0)\ge\tfrac14|x_{0i}^2(U_0)|`$,
    since $`|x_{0i}^2(U_0)|\le\tfrac32|X|+I_0`$.
  - Otherwise
    $`|x_{0i}^2(U_t)|\ge\max(|X|/2,|I_1|)\ge\tfrac13|x_{0i}^2(U_1)|`$.
- *Wrong side* ($`I_1>0`$). By Lemma H1, $`I_1\le(h_0/w)|X|`$, so
  $`|x_{0i}^2(U_1)|\le2|X|\le4|x_{0i}^2(U_t)|`$.

*Where $`|X|\le2K_i`$, on the right side with $`|a_i|\ge c\min(1,d)`$ in the inner zone* (case (i) above),
Lemma H2″ gives the claim with the constant $`1/(2+\theta+2C_p)`$.

*Elsewhere where $`|X|\le2K_i`$*, (M) with the factor 2 gives
$`I_0\ge(4h_0/w)K_i`$.

- *Right side, $`u|A|\le|X|/2`$.* As above, $`|x_{0i}^2(U_t)|`$ is at
  least $`\tfrac13|x_{0i}^2(U_1)|`$, or at least $`I_0`$. And
  $`|x_{0i}^2(U_0)|\le3K_i+I_0\le\big(1+3w/(4h_0)\big)I_0`$.
- *Right side, $`u|A|>|X|/2`$.* Then $`u>|X|/(2K_i)`$.
  - If $`I_0\le|I_1|`$, then $`|\operatorname{Im}|\ge I_0`$ as before.
  - Otherwise
    $`|\operatorname{Im}|=uI_0+(1-u)|I_1|\ge\max(uI_0,|I_1|)\ge\max\big((2h_0/w)|X|,|I_1|\big)\ge(h_0/w)|x_{0i}^2(U_1)|`$.
- *Wrong side, $`u|A|\le|X|/2`$.* Then
  $`|x_{0i}^2(U_t)|\ge|X|/2\ge\tfrac14|x_{0i}^2(U_1)|`$.
- *Wrong side, $`u|A|>|X|/2`$.* Then $`|X|<2uK_i`$, and
  $`\operatorname{Im}\le-uI_0+(1-u)(h_0/w)|X|\le-uI_0+2u(h_0/w)K_i\le-uI_0/2`$.
  So
  $`|x_{0i}^2(U_t)|\ge uI_0/2\ge(h_0/w)|X|\ge\tfrac{h_0}{2w}|x_{0i}^2(U_1)|`$.

The smallest of these constants is $`h_0/(2w)`$, provided $`2+\theta+2C_p\le2w/h_0`$
(at most 4 against $`10^5`$ for the values used). $`\blacksquare`$

*Numerically* the ratio is 1 (`homotopy_uniform_bound`: 5 647 points,
41 values of $`t`$). This sample does not test the constant:

- on 4 945 of the points $`|X|\ge2K_i`$, where the bound is trivial;
- on the rest $`I_0\ge1.4\times10^3K_i`$.

An internal review made a 50-digit check, with the exact minimum over
$`t`$, on 4 335 point–shift pairs:

- closing edges inside the cusp balls, down to $`d=10^{-10}`$;
- $`L_{12}`$ beyond the cusps, down to $`10^{-14}`$;
- both sides of the sign change near $`L_3`$.

It also finds 1, with $`(h_0/w)K_i/b_i\le2.3\times10^{-8}`$. It did not go to the
prolongations beyond $`x_3`$ and $`x_4`$ at smaller $`d`$, where that ratio is large.

**Lemma H5′ (uniform bound along step 1).** Off the edges, for
$`\sigma\le\lambda\le1`$,

```math
|x_{0i}^2(x+i\lambda V)|\ \ge\ c_6\,|x_{0i}^2(x+i\sigma V)| .
```

Here $`c_6=\tfrac14`$ where $`\hat b_i=-V\cdot(x-x_i)\ge0`$ in the inner
zone and in the outer zone at $`|x|\ge\varrho_1:=\max(2R,\ \max_iu_i^2/c_u)`$,
and some $`c_6>0`$ elsewhere.

*Proof.* Here $`x_{0i}^2(x+i\lambda V)=X-\lambda^2V^2-2i\lambda\hat b_i`$.
Where $`\sigma=1`$ there is nothing to prove. This includes a
neighbourhood of the edges and the cusps, since $`V`$ vanishes there and
is Lipschitz.

- *Near the cones* ($`\hat b_i\ge0`$), suppose that $`|V^2|\le\hat b_i`$
  wherever $`|X|<2|V^2|`$.
  - If $`|X|\ge2\lambda^2|V^2|`$, then
    $`|x_{0i}^2(\lambda)|\ge\max(|X|/2,\,2\lambda\hat b_i)`$, while
    $`|x_{0i}^2(\sigma)|\le\tfrac32|X|+2\sigma\hat b_i\le4\max(|X|/2,\,2\lambda\hat b_i)`$.
  - Otherwise $`|x_{0i}^2(\lambda)|\ge2\lambda\hat b_i`$ and
    $`|x_{0i}^2(\sigma)|\le3\lambda^2|V^2|+2\sigma\hat b_i\le5\lambda\hat b_i`$.

  The hypothesis holds in two places.
  - *The inner zone.* There $`|X|<2|V^2|\le2v^2\le\delta_0`$, and Lemma 6
    of GATE_6_CONTOUR gives $`|V^2|\le\theta\hat b_i`$ with
    $`\theta=1.9\times10^{-5}`$.
  - *The outer zone at $`|x|\ge\varrho_1`$.* There $`V=-\kappa'\Theta(n+u)`$,
    with $`n=x-x_i`$, $`u=x_i-c_\mp`$ timelike and $`0\le\Theta\le1`$; the
    past nappes are the mirror image.
    - $`\{|X|<2|V^2|\}`$ lies in $`\{|n^2|<\omega r\}`$. Indeed, if
      $`|n^2|\ge\omega r`$, condition (I) gives
      $`|V^2|\le\kappa'^2|n^2|+\omega r/4<|n^2|/2`$. On
      $`\{|n^2|<\omega r\}`$ the proof of Lemma 9 gives $`\Theta=1`$ and
      $`n\cdot u\ge c_ur\ge u^2`$.
    - There $`\hat b_i=\kappa'(n^2+n\cdot u)`$ and
      $`|V^2|=\kappa'^2|n^2+2n\cdot u+u^2|`$. So on $`\{|X|<2|V^2|\}`$,
      $`|V^2|\le3\kappa'^2n\cdot u/(1-2\kappa'^2)`$ and
      $`\hat b_i\ge\kappa'(n\cdot u-2|V^2|)>0`$.
    - Hence $`|V^2|\le3\kappa'\hat b_i/(1-8\kappa'^2)\le4\kappa'\hat b_i`$,
      since $`32\kappa'^2\le1`$ ($`\kappa'<0.13`$ by (I)).
- *Away from the cones in the outer zone* ($`\hat b_i<0`$). By the proof
  of Lemma 10(c), $`n^2-\lambda^2V^2`$ is negative for
  $`0\le\lambda\le1`$.
  - Its modulus is at least $`c|X|`$ and at least $`c|n|`$ at large
    $`|x|`$, from the two cases there:
    - with $`n\cdot u\ge0`$, it is at least $`(1-\kappa'^2)|X|`$, and
      $`|X|>n\cdot u`$ forces $`|X|\ge c\min(|n|,|n|^2)`$. To see this,
      write $`n=a\hat u+n_\perp`$ with $`n_\perp\cdot u=0`$. Then $`a\ge0`$
      and $`|n_\perp|_u^2>a^2+a\sqrt{u^2}`$. If $`|n_\perp|_u^2\ge2a^2`$
      then $`|n^2|\ge c|n|^2`$; otherwise $`|n^2|>a\sqrt{u^2}\ge c|n|`$;
    - with $`n\cdot u<0`$, it is at least $`c|\vec n|^2`$.
  - Since $`|x_{0i}^2(\sigma)|\le|X|+v_{\max}^2+2v_{\max}|n|`$, the
    bound holds with some $`c_6>0`$.
- *Elsewhere.* Take the compact part $`|x|\le\varrho_1`$, off a
  neighbourhood of the edges. There $`\sigma\ge\sigma_1>0`$, and the
  family $`x+i\lambda V`$, $`0<\lambda\le1`$, meets the cones only on
  the edges (step (1) of the proof of (a)). By compactness
  $`|x_{0i}^2(\lambda)|`$ is bounded below there, and
  $`|x_{0i}^2(\sigma)|`$ above. $`\blacksquare`$

*Numerically* (`shrink_uniform_bound`, float64): 4 985 point–shift pairs
(about 1 000 base points), at radii 0.5, 2, 5, $`10^2`$, $`10^4`$,
$`10^6`$, none in the blend zone, with 400 values of $`\lambda`$. Points
with $`\hat b_i<0`$ are skipped.

- In float64 the cancellation set $`X=\lambda_*^2V^2`$ is reached at radii
  $`\ge10^2`$ only for $`\lambda_*`$ close to 1.
- On the sampled points the smallest ratio is 1, and
  $`|V^2|/\hat b_i\le5.6\times10^{-3}`$ where $`|X|<2|V^2|`$.

A 40-digit check from an internal review placed points exactly on the
cancellation set, in all three zones, out to $`r=10^6`$: 11 340
point–shift pairs. It finds the ratio 1 and
$`|V^2|/\hat b_i\le5.7\times10^{-3}`$, the largest next to $`r=2R`$. At
$`\hat b_i<0`$ the ratio is also 1.

*The shrunk contour at $`\varepsilon=0`$.* $`\Sigma_\sigma`$ is
integrable at $`\varepsilon=0`$.

- Where $`\sigma=1`$, it coincides with $`\Sigma`$ (GATE_6_CONTOUR
  section 10). This includes a neighbourhood of the edges and the cusps.
- On compact sets away from the edges its invariants are bounded below,
  since the family $`x+i\lambda V`$ meets the cones only on the edges.
- At $`r=|x-c|\ge2R`$, for each $`i`$: where $`|n_i^2|<\omega r`$, the
  proof of Lemma 9 gives $`\Theta=1`$ and $`n\cdot u\ge c_ur`$, and
  $`\sigma<1`$ since $`|V|\ge\kappa'(r-\tau_0)>v_{\max}`$. So:
  - $`\sigma\hat b_i=v_{\max}(n^2+n\cdot u)/|n+u|\ge v_{\max}(c_u-\omega)r/(r+\tau_0)\ge c'v_{\max}`$,
    with $`c'=c_u/4`$ for $`r\ge\tau_0`$ (numerically
    $`\sigma\hat b_i/v_{\max}\ge3.0`$ for $`r\ge16`$);
  - $`|\sigma^2V^2|\le v_{\max}^2`$, so
    $`|x_{0i}^2(\Sigma_\sigma)|\ge\tfrac12|X_i-i\varepsilon_\sigma|`$ with
    $`\varepsilon_\sigma=2c'v_{\max}`$.

  Where $`|n_i^2|\ge\omega r`$, $`|X_i|\ge\omega r\ge c|n_i|`$ and
  $`|x_{0i}^2(\Sigma_\sigma)|\ge|X_i|-v_{\max}^2\ge\tfrac14|X_i-i\varepsilon_\sigma|`$.
  Both hold for the four invariants at once.
- The integrand is therefore dominated by that of
  $`I_{\varepsilon_\sigma}`$. That is absolutely integrable by Lemma
  13.1′, with the logarithms as in Lemma H4, part 5.

**Lemma N (the null lines resolved).**

*Setting.* Use the coordinates of Proposition T′: $`|s|=1`$, $`t=-T`$,
$`x_0=x_2+\alpha p_1+\beta p_2+(y_1,y_2)`$. The three null lines are
- $`L_{12}=\{\beta=0,\ y=0\}`$,
- $`L_3=\{\beta=1,\ y=0\}`$,
- $`L_4=\{\beta=-T,\ y=(c/2,0)\}`$.

Along each line take the weighted blow-up with weight 2 on the
$`p_2`$-coordinate and 1 on each transverse coordinate. In the chart
$`\beta-\beta_i=\mp\lambda^2u`$, $`y-y_i=\lambda v`$:

- *Along $`L_3`$ and $`L_4`$.* Only $`x_{03}^2`$, respectively $`x_{04}^2`$,
  vanishes on the exceptional divisor. Exactly,
  $`x_{03}^2=\lambda^2(\alpha u-|v|^2)`$ and
  $`x_{04}^2=\lambda^2((T-\alpha)u-|v|^2)`$. So:
  - the form $`d^4x_0/\prod x_{0i}^2`$ vanishes to first order there
    (pole order $`-1`$), and the divisor is not polar;
  - $`z`$ has weight $`-2`$ on the divisor of $`L_3`$ and $`+2`$ on that
    of $`L_4`$, so with the weight $`z^p`$ the form is
    $`O(\lambda^{1-2\operatorname{Re}p})\,d\lambda`$ along $`L_3`$ and
    $`O(\lambda^{1+2\operatorname{Re}p})\,d\lambda`$ along $`L_4`$, that is
    $`O(\lambda^{1-2|\operatorname{Re}p|})\,d\lambda`$;
  - the zero of the vanishing invariant is
    $`\alpha_3=|v|^2/u`$, respectively $`\alpha_4=T-|v|^2/u`$.
- *Along $`L_{12}`$, the extended edge $`(1,2)`$.* $`x_{01}^2`$ and
  $`x_{02}^2`$ both vanish to order 2. So:
  - the divisor carries a log pole, and $`z`$ is a coordinate on it: this
    is the collinear blow-up of that edge, extended along the line;
  - the zeros are $`\alpha_2=-|v|^2/u`$ and $`\alpha_1=-1-|v|^2/u`$. They
    differ by 1; the interval between them is the edge segment $`(-1,0)`$
    translated by $`-|v|^2/u`$, and is the segment itself only on
    $`\{v=0\}`$.

The zeros are continuous functions on the exceptional divisor, with values
in $`\mathbb P^1`$; they reach $`\alpha=\infty`$ exactly on $`u=0`$. All
of this is exact (`pinch_regions.null_line_blowups`), and the expectations
were fixed before the computation. In $`D=4+2\eta`$ the measure weight is
$`3+2\eta`$, and the pole on the divisor of $`L_{12}`$ is
$`\lambda^{2\eta-1}d\lambda`$. The $`u`$-chart is a $`\mathbb Z/2`$
orbifold chart. $`\blacksquare`$

*What it gives.*

- *Item 2 of the ledger (the faces on the lines).* If the chains lift to
  this blow-up (not checked; see the ledger in GATE_6_PROOF), their
  relative faces near $`L_3`$, $`L_4`$ lie on divisors where the form
  vanishes, with periods $`O(\lambda^{2-2|\operatorname{Re}p|})`$.
- *Near $`L_{12}`$.* Those faces lie on the collinear divisor of the edge
  $`(1,2)`$, where the form has a log pole. Off the segment the
  Lorentzian collinear jump is zero (the edge statement, CUSP_LOCAL_MODEL
  section 8). This is consistent with Proposition H, where the face
  integrals on $`L_{12}`$ beyond the cusps tend to 0, but there it is
  proved by a different argument (coarea and the rank-one structure).
- *Item 1 (one chain from $`\Sigma_1`$ to $`K`$).* The special base points
  of the slices are where these lines meet the base. Over the blown-up
  base, the zeros move continuously, so the slice homologies form one
  family, except over $`\{u=0\}`$ in the exceptional divisors, where a zero
  is at infinity.

*What it does not give.*
- The construction of that one chain with control of its faces. In
  particular, the null field $`h`$ and the keyholes near $`\{u=0\}`$, and
  the integrability of the keyhole family next to the divisors.
- The cusps on the lines, where these blow-ups meet the fans of
  GATE_6_CLOSURE section 3.

**Lemma S (the slices are one chain).** Write the base as $`B`$: the real
coordinates transverse to $`p_1`$, namely $`\beta`$, the transverse
coordinates, and the extra dimensions. For $`b\in B`$:
- $`\gamma_b`$ is the slice of the end chain, a graph over the real line of
  $`\alpha`$;
- $`K_b`$ is the slice of the keyhole chain;
- $`D_b`$ is the 2-chain in the complex $`\alpha`$-line of $`b`$ between
  them, closed by an arc $`|\alpha|=R(b)`$ and avoiding the zeros and the
  cuts of the weight.

Let $`B_\delta`$ be $`B`$ without:
- the $`\delta`$-tubes around the projections of the edges;
- the $`\delta`$-tubes around the special base points of $`L_{12}`$,
  $`L_3`$, $`L_4`$;
- $`\{|b|>1/\delta\}`$ and $`\{m<\delta\}`$.

Then $`D_\delta=\bigcup_{b\in B_\delta}\{b\}\times D_b`$ is one chain in the
complement of the polar divisor, with

```math
\partial D_\delta=\Sigma_1|_{B_\delta}-K|_{B_\delta}+A_\delta+V_\delta .
```

Here $`A_\delta`$ is the family of arcs. $`V_\delta`$ consists of the
*vertical* faces: over $`\partial B_\delta`$, and over the hypersurfaces of
$`B_\delta`$ where $`D_b`$ is re-chosen. That happens where two zeros on one
side meet, where a cut is re-routed, or where a zero passes through
$`\alpha=\infty`$ (the hyperplanes $`a_i=0`$). The other potential faces are
not there: zeros cannot cross the graph (Proposition H (a)), and the meetings
of keyholes with arcs have codimension 2. (The $`\delta`$-tubes are in
fact redundant: every edge and special point lies at $`m=0`$, which the
excision $`\{m<\delta\}`$ already removes.)

1. *The form vanishes identically on every vertical face.* On the set where
   $`b`$ is real, write $`x=x(b)+\alpha p_1`$. Then
   $`\Omega=F\,J\,db_1\wedge\dots\wedge db_{D-1}\wedge d\alpha`$, with $`J`$
   constant and no $`d\bar\alpha`$, since $`F`$ is holomorphic. A vertical
   face lies over a base hypersurface of dimension $`D-2`$. Any $`D`$ of its
   tangent vectors have base components in a $`(D-2)`$-dimensional space,
   so the base $`(D-1)`$-form vanishes on them.
2. *The arcs.* On the slice of $`b`$, $`x_{0i}^2=X_i+a_i\alpha`$, with
   $`a_1=a_2=\beta s`$, $`a_3=(\beta-1)s`$, $`a_4=(\beta+T)s`$, and
   $`(a_i,X_i)\ne(0,0)`$ on $`B_\delta`$ (equality only on $`L_i`$, at
   $`m=0`$).
   - Take $`R(b)\ge2\max_{a_i\ne0}|X_i/a_i|`$, piecewise constant in $`b`$;
     its jumps add vertical faces.
   - On $`|\alpha|=R(b)`$, $`|x_{0i}^2|\ge\max(|a_i|R/2,|X_i|)`$. At most
     two invariants (near $`\beta=0`$) do not grow with $`R`$, and where one
     is constant $`|z|\le C(\delta)R`$. Hence
     $`\int_{\rm arc}|\Omega|\le C(\delta)/R`$ uniformly on $`B_\delta`$.
   - $`R(b)`$ is unbounded near $`\beta\in\{0,1,-T\}`$, where a zero of the
     slice passes through $`\alpha=\infty`$ and changes group. There the
     slice integrand decays only like $`|\alpha|^{-2}`$ ($`\beta=0`$) or
     $`|\alpha|^{\sigma-3}`$ ($`\beta=1,-T`$): measured, the arc integral
     falls like $`R^{-1}`$ at $`\beta=0`$ and $`R^{\sigma-2}`$ at
     $`\beta=1`$.
   - So $`D_\delta`$ is unbounded, and Stokes' theorem is applied to
     $`D_\delta\cap\{|\alpha|\le R_0\}`$. Its face at $`|\alpha|=R_0`$ is
     not vertical; it obeys the same bound and tends to 0 as
     $`R_0\to\infty`$.

   (An earlier version claimed a uniform $`O(|\alpha|^{-4})`$ decay; an
   internal review found it false near those hyperplanes.)

So $`\int_{\Sigma_1|_{B_\delta}}\Omega=\int_{K|_{B_\delta}}\Omega`$ for
every $`\delta>0`$. As $`\delta\to0`$ the left side tends to
$`\int_{\Sigma_1}\Omega`$ (Lemma H4). The right side tends to the integral
over $`K`$ taken as an *iterated* integral, slices first, by dominated
convergence with
$`|\int_{K_b}\Omega|=|\int_{\gamma_b}\Omega|\le\int_{\gamma_b}|\Omega|`$.
The excised chains $`(\Sigma_1-K)|_{B\setminus B_\delta}`$ are the
relative faces; their periods tend to 0. $`\blacksquare`$

*Scope.* The lemma is an identity of iterated integrals over one chain
$`D_\delta`$. The integral over $`K`$ is the iterated one, as $`K`$ enters
Propositions A″, R and R′. Lemma S′ below makes it an integral over $`K`$
as a chain, for keyholes whose circle is comparable to the distance to
the nearest other zero. The strip of holomorphy of
$`f`$ over the region swept by $`D_b`$ is inherited from Proposition H,
step 3. The lemma uses no resolution:
the special base points are excised, and the faces there are vertical or
have vanishing periods.

**Lemma S′ (the keyhole chain is absolutely integrable).** Let both
diagonals be spacelike, $`0<\eta<\tfrac12`$, $`h_0/w\le\tfrac12`$, and let
$`F`$ be as in Proposition H. In the slice of $`b\in B`$, by the theorem
"two edges" of CUSP_LOCAL_MODEL section 9, at most one zero $`\alpha_i`$
lies apart. Let $`K_b`$ be a keyhole around it:
- a circle $`|\alpha-\alpha_i|=r_b`$ with $`\theta_1D_b\le r_b\le(1-\theta_2)D_b`$
  ($`D_b`$ the distance from $`\alpha_i`$ to the nearest other zero,
  $`\theta_1,\theta_2>0`$ fixed);
- the two lips of a ray from $`\alpha_i`$ in the closed quarter plane on its
  half-plane side, pointing away from the other zeros. This includes the
  vertical ray, and the real ray $`u_3>0`$ of CUSP_LOCAL_MODEL section 11.1
  and Propositions R and R′.

Let $`G_b`$ be the majorant of Lemma H4 on the slice, times
$`|1+i\partial_\alpha h|`$: $`|z|^\sigma/\prod_k|x_{0k}^2|`$ for $`z^p`$,
$`(1+\sum_k|\log|x_{0k}^2||)^q/\prod_k|x_{0k}^2|`$ for $`f(\log z)`$. Then, for
almost every $`b`$,

```math
\int_{K_b}|\Omega|\ \le\ C\int_{\gamma_b}G_b\,|d\alpha| ,
```

with $`C`$ depending only on $`\theta_1`$, $`\theta_2`$, $`h_0/w`$,
$`1/(1-2|\sigma|)`$, $`|\operatorname{Im}p|`$, $`q`$ and the constant of the
weight. Hence $`\int_K|\Omega|\le C\int_{\Sigma_1}G<\infty`$ (proof of Lemma
H4): $`K`$ is absolutely integrable as a chain, and the iterated integral
of Lemma S is the integral over $`K`$. In non-integer $`D`$ "as a chain"
means this statement for the product measure of the base, which carries
the extra dimensions radially with $`m^{2\eta-1}`$.

*Proof.*

1. *One zero apart.* With $`a_1=a_2=\beta s`$, $`a_3=(\beta-1)s`$,
   $`a_4=(\beta+T)s`$ ($`s<0<T`$), the groups (the zeros that need $`h>0`$
   and those that need $`h<0`$) are:
   - $`\{4\}\,|\,\{1,2,3\}`$ for $`-T<\beta<0`$;
   - $`\{3\}\,|\,\{1,2,4\}`$ for $`0<\beta<1`$;
   - otherwise one group is empty, and $`K_b=0`$.

   The $`a_i`$ depend on $`\beta`$ only, in every dimension, so a split of
   two against two never occurs. By the separation in the proof of Lemma
   H4, the single zero is at one end of the ordering. So the nearest other
   zero, at distance $`D=D_b`$, is the other end of the gap, and
   $`s_*=\alpha_i\pm D/2`$.
2. *Upper bound on $`K_b`$.* Put
   $`M=\hat W/\big(|a_i|\prod_{k\ne i}|x_{0k}^2(\alpha_i)|\big)`$, with
   $`\hat W`$ the size of the weight's bound at scale $`D`$. For $`k\ne i`$
   and $`a_k\ne0`$, $`|x_{0k}^2(\alpha)|=|a_k||\alpha-\alpha_k|`$.
   - On the circle this is at least $`\theta_2|x_{0k}^2(\alpha_i)|`$, and
     $`|x_{0i}^2|=|a_i|r_b`$.
   - On the lips, $`|x_{0k}^2|\ge|a_k|\max(|\alpha_i-\alpha_k|,\tau)`$ at
     distance $`\tau`$ from $`\alpha_i`$. For $`\tau\ge D`$ the factors of
     $`x_{0i}^2`$ and of the nearest other invariant give decay
     $`(D/\tau)^2`$, while the weight grows at most like
     $`(\tau/D)^{2|\sigma|}`$ or $`(1+\log(\tau/D))^q`$.
   - Since $`2|\sigma|<1`$, the keyhole contributes at most
     $`CM\big[(1+\log\theta_1^{-1})\theta_1^{-|\sigma|}+(1-2|\sigma|)^{-1}\big]`$.
   - The jump across the cut is a factor $`e^{2\pi ip}`$ (or a bounded
     difference of $`f`$), of bounded modulus.
3. *Lower bound on $`\gamma_b`$ near $`\alpha_i`$.* On $`|\alpha-\alpha_i|\le D/2`$,
   $`|h|\le h_0c\,|\tanh((s_*-\alpha)/w)|\le(h_0/w)|s_*-\alpha|\le(h_0/w)D`$.
   This holds because $`c\le1`$, and $`s_*`$ and the groups are fixed along
   the line.
   - So $`|x_{0i}^2(\gamma)|\le|a_i|\big(|\alpha-\alpha_i|+(h_0/w)D\big)`$.
   - For $`k\ne i`$, $`|x_{0k}^2(\gamma)|\le(3/2+h_0/w)|x_{0k}^2(\alpha_i)|\le2|x_{0k}^2(\alpha_i)|`$,
     using $`h_0/w\le\tfrac12`$.
   - The Jacobian factor is $`|1+i\partial_\alpha h|\ge1`$ (it is exactly
     $`1+i\partial_\alpha h`$ by the matrix determinant lemma, with
     $`\partial_\alpha h`$ real).
   - The bound $`G_b`$ of the weight on that part of $`\gamma_b`$ is at least
     $`c\hat W`$ times the power or logarithm of
     $`|a_i|(|u|+(h_0/w)D)`$, and the integral of
     $`(|u|+(h_0/w)D)^{e_i\sigma-1}D^{-e_i\sigma}`$ over $`|u|\le D/2`$ is at
     least $`c(\sigma)`$ ($`e_3=-1`$, $`e_4=+1`$).
   - Hence $`\int_{\gamma_b}G_b|d\alpha|\ge cM`$.
4. *Weights.* For $`z^p`$, $`|\operatorname{Im}L|\le2\pi`$ on $`\gamma_b`$
   and on $`K_b`$ ("two edges"), so $`|z^p|=e^{O(|\operatorname{Im}p|)}|z|^\sigma`$
   on both. For $`f(\log z)`$ only the upper bound
   $`|f|\le A(1+|L|)^q`$ is available, which is why the comparison is with
   $`G_b`$ and not with $`|\Omega|`$ on $`\gamma_b`$.
5. *Conclusion.* Steps 2 and 3 give
   $`\int_{K_b}|\Omega|\le C\int_{\gamma_b}G_b|d\alpha|`$.
   - On $`\Sigma_1`$, $`W=hp_1`$ is of rank one along $`p_1`$ and has no part
     in the extra dimensions, so
     $`\int_{\Sigma_1}G=\int_B\int_{\gamma_b}G_b\,|d\alpha|\,db`$ (Tonelli).
   - On $`K`$, $`\Omega=FJ\,db\wedge d\alpha`$ with $`b`$ real, so
     $`\int_K|\Omega|=\int_B\int_{K_b}|\Omega|\,db`$; $`b\mapsto K_b`$ is
     measurable.
   - The exceptional $`b`$ ($`\beta\in\{0,1,-T\}`$, the base points of the
     lines, the edges) form a null set. Near the hyperplanes
     $`a_k=0`$ the zeros run to infinity and $`D_b`$ with them; the bounds
     are scale-free, so the constants stay uniform. $`\blacksquare`$

*The radius.* With $`r_b<\theta_1D_b`$ the lips gain a factor
$`(1+\log(D_b/r_b))(D_b/r_b)^{(-e_i\sigma)_+}`$.
- If $`e_i\operatorname{Re}p>0`$ (the keyhole of $`x_{03}^2`$ with
  $`-1<\operatorname{Re}p<0`$, that of $`x_{04}^2`$ with
  $`0<\operatorname{Re}p<1`$), the circle may be shrunk to 0, with
  $`C\propto1/|\operatorname{Re}p|`$.
- Otherwise the base integral of that factor must be bounded separately,
  as Proposition R does for its cap.
- So the keyholes actually used downstream are covered only in part:
  - R′'s circle $`|u_3|=r_0(b^2+\tilde\rho)`$ next to $`x_3`$ is covered
    (there $`r_b/D_b\ge r_0`$).
  - R′ part 1 with a fixed $`r_0`$, R's cap, the loops of A″ inside the
    tubes, and R′'s range of $`\operatorname{Re}p`$ beyond Proposition H
    need their own dominating functions. Those propositions provide them.
  - The passage from this $`K`$ to those keyholes is again a family of
    slice homologies, made one chain by Lemma S's construction.

*Checks* (criteria fixed before each run; failures kept):

- Slice model of CUSP_LOCAL_MODEL section 9, with a null field much
  stronger than the real one ($`h_0=0.05`$, width 0.3), $`F=1`$ and
  $`|z|^{0.2}`$: largest ratio 1.6 (criterion at most 10).
  - Of the 1 446 ratios, 960 are trivial zeros ($`K_b=0`$), and at most 78
    of the 486 non-trivial ones come from physical base points
    ($`\kappa^2\le\rho`$).
  - The family "next to same-side collisions" was vacuous, and so was
    the negative control that rested on it, which failed as specified.
    That is step 1: the minority group never has two zeros.
  - The family "next to pinches" used unphysical base points: still a
    valid test of the inequality for four lines, but not of the physical
    slices.
- Position space, with the actual null field ($`h_0=10^{-6}`$, $`w=0.05`$,
  the cusp cutoff, `contour_homology.keyhole_slice_ratio`): largest ratio
  0.27 on 620 lines (about 333 with a keyhole).
  - An inline run on 57 further lines within $`10^{-5}`$ to $`10^{-3}`$ of
    $`L_{12}`$, $`L_3`$, $`L_4`$ gave 0.16.
  - Closer to the lines, double precision could not separate the groups.
- An internal review, with its own code:
  - *Slice model:* 155 physical base points in seven families, within
    $`10^{-10}`$ of $`\beta\in\{0,1,-T\}`$, at the pinches down to
    $`D\approx10^{-12}`$, next to $`x_2`$, and for $`\rho`$ up to $`10^6`$. The
    largest ratio is 0.77 for real weights and 5.2 for $`z^{0.2+1.5i}`$
    (the factor $`e^{O(|\operatorname{Im}p|)}`$).
  - *Shrunk circles:* with the integrable sign, at most 0.84; with the
    other sign the keyhole grows as predicted.
  - *Position space:* 250 lines with the zeros at 60 digits, within
    $`10^{-13}`$ of the lines, $`10^{-10}`$ of the cusps and $`10^{-12}`$ of
    the edges: largest ratio 0.24.
  - One of its runs failed numerically and is recorded: a circle below
    float resolution gave a negative modulus integral. Its first sampler
    for one pinch family hung before computing any ratio; it was fixed
    with the criteria unchanged.

**Theorem L (the contour and the keyhole chain are one class).** Let
$`\Sigma`$, $`\Sigma_\sigma`$, $`\Sigma_1`$ and $`K`$ be the chains of
Proposition H and Lemma S, under their hypotheses: spacelike diagonals,
$`0<\eta<\tfrac12`$, and the $`D`$-dimensional contour of CUSP_LOCAL_MODEL
Theorem 13.3.
- Let $`m`$ be the complex radial coordinate of the extra dimensions (on
  $`\Sigma`$ it is $`m(1+i\sigma)`$ with $`|\sigma|`$ bounded, GATE_6_CONTOUR
  (A.2)). In this theorem $`\sigma`$ is that radial factor, not the
  parameter of the shrink $`\Sigma_\sigma`$ of Proposition H.
- Let $`X\subset\mathbb C^5`$ be the complement of the four cones
  $`x_{0i}^2-m^2=0`$ ($`x_{0i}^2`$ the four-dimensional invariant) and of
  $`m=0`$, and $`\mathcal L`$ the rank-one local system of the form ($`z^p`$
  and the twist $`m^{2\eta-1}`$; $`z`$ is nowhere zero on $`X`$).

Then $`\Sigma`$, $`\Sigma_\sigma`$, $`\Sigma_1`$ and $`K+F_0`$ are locally
finite twisted cycles in $`X`$ and represent one class in
$`H^{\rm lf}_5(X;\mathcal L)`$. Here $`F_0=H\times(D_{0+}-D_{0-})`$ is the
vertical 5-chain over $`H=\{\beta=0\}`$:
- $`H`$ is oriented by $`(y_1,y_2,m)`$ when the base is oriented by
  $`(\beta,y_1,y_2,m)`$;
- $`D_{0+}-D_{0-}`$ is the $`\alpha`$-plane minus the two keyhole regions:
  the keyhole of $`x_{03}^2`$ closed upward (the limit from $`\beta>0`$) and
  that of $`x_{04}^2`$ closed downward (the limit from $`\beta<0`$), with
  the complex orientation.

Since $`\beta=p_1\cdot(x_0-x_2)/(p_1\cdot p_2)`$ is complex-linear, $`F_0`$
lies in a complex hyperplane, every holomorphic 5-form vanishes on it, and
$`\int_K\Omega=\int_{K+F_0}\Omega`$ (the left side converges by Lemma S′).

*Proof.*

1. *Continuity of the null field for $`m>0`$.* In $`D=4+2\eta`$ the edges
   and the null lines $`L_{12}`$, $`L_3`$, $`L_4`$ lie in $`\{m=0\}`$, outside
   $`X`$ (Lemma S). For $`m>0`$ the zeros on the line $`x+sp_1`$ are
   $`s_i=-(X_i-m^2)/a_i`$, with $`a_i`$ independent of $`m`$.
   - Where $`a_i=0`$, $`x-x_i`$ is orthogonal to the null vector $`p_1`$, so
     $`X_i\le0`$ and $`m^2-X_i\ge m^2>0`$. So $`s_i\to+\infty`$ as $`a_i\downarrow0`$
     and $`s_i\to-\infty`$ as $`a_i\uparrow0`$: a zero changes group only
     through $`\pm\infty`$, where it is extremal and does not move $`s_*`$.
   - At $`\beta=0`$ the zeros of $`x_{01}^2`$ and $`x_{02}^2`$ ($`a_1=a_2`$)
     switch together, but they are never alone in their group. One group
     still holds the zero of $`x_{04}^2`$ for $`\beta>0`$, the other that of
     $`x_{03}^2`$ for $`\beta<0`$.
   - When a group empties, $`s_*\to\pm\infty`$, with the matching value
     $`\pm h_0c`$ of $`h`$ ($`+`$ at $`\beta=1`$, $`-`$ at $`\beta=-T`$).
   - The separation of the groups is strict for $`m>0`$. The edges lie at
     $`m=0`$, and by Lemma H4's causal argument in $`\mathbb R^{1,3+k}`$ (two
     null steps whose sum is null or zero are collinear) a coincidence of
     the groups forces the extra coordinates to vanish.
   - The amplitude $`c=\min(1,\hat d/\delta_1)`$, with $`\hat d`$ the
     distance to the cusps in $`\mathbb R^{4+k}`$, is 1-Lipschitz. This
     choice defines $`\Sigma_1`$ in $`D`$ dimensions.
   - So $`h=h_0c\tanh(s_*/w)`$ is continuous and piecewise smooth on
     $`\{m>0\}`$. Its derivatives are of order $`1/(|u|^2+m^2)`$ next to the
     lines, with $`u`$ the transverse offset; that matters only for
     estimates at the divisor.
   - An internal review checked this on a slice model with the extra
     dimensions radial (the repository's `null_field` is four-dimensional).
     Over 4 000 random points the jump of $`h`$ across a step of
     $`2\times10^{-9}`$ in $`\beta`$ is at most $`9\times10^{-8}`$ at $`\beta=0`$, and 0
     at $`\beta=1`$ and $`-T`$.
2. *Shrink and null field.* The swept maps of steps 1 and 2 of
   Proposition H are therefore continuous on $`\{m>0\}`$.
   - By Proposition H (a) they meet no cone inside $`X`$.
   - Since $`|\sigma|`$ is bounded on $`\Sigma`$, a compact set of $`X`$ pulls
     back to $`m`$ bounded above and below and to bounded $`x`$. So the maps
     are proper into $`X`$, and they are locally finite chains with
     boundaries $`\Sigma-\Sigma_\sigma`$ and $`\Sigma_\sigma-\Sigma_1`$.
   - Proposition H (a) is used in $`D`$ dimensions. It is written out
     after the proof ("Proposition H (a) in $`D`$ dimensions"): the
     substitution $`\rho\to\rho+m^2`$ of GATE_6_PHASE 9.8 and
     GATE_6_CONTOUR Appendix A, carried through Lemmas H1 and H2.
3. *Closing.* On each of the ranges $`\beta<-T`$, $`-T<\beta<0`$,
   $`0<\beta<1`$ and $`\beta>1`$ there is at most one keyhole per slice
   (Lemma S′, step 1). The 2-chain $`D_b`$ with $`\partial D_b=\gamma_b-K_b`$ is
   unbounded toward $`\alpha=\infty`$, so no arcs are needed in locally
   finite chains. It contains no zero (the keyhole's radius is below the
   distance to the nearest other zero) and needs no cut (twisted
   coefficients). It depends continuously on $`b`$.
   - At $`\beta=1`$ and $`\beta=-T`$ the keyhole leaves every compact set of
     $`X`$.
   - At $`\beta=0`$ the closing side changes, while $`\Sigma_1`$ is
     continuous. With the orientations above, $`\partial\{\beta>0\}=-H`$ and
     $`\partial\{\beta<0\}=+H`$. So $`\partial\big(\bigcup_b\{b\}\times D_b\big)=\Sigma_1-K-F_0`$
     and $`\partial K=-\partial F_0`$.
   - The other re-choices listed in Lemma S do not occur: two zeros meeting
     on one side, re-routed cuts, a piecewise radius. $`\blacksquare`$

**Proposition H (a) in $`D`$ dimensions** (used in step 2). Write
$`\hat x=(x,\chi)\in\mathbb R^{1,3+k}`$ with $`m=|\chi|`$,
$`\hat n_i=\hat x-x_i`$, $`\hat X_i=\hat n_i^2=X_i-m^2`$ and
$`\hat\rho=\rho+m^2`$. Take for $`\hat V`$ the $`D`$-dimensional field of
GATE_6_CONTOUR Appendix A (`feynman_contour.field_extended`); its extra
component is a real multiple of $`\chi`$. Everything depends on $`\chi`$
only through $`m`$, so $`k=1`$ covers every $`k`$.

1. *What does not change.* $`p_1`$ has no extra component. So
   $`a_i=2p_1\cdot\hat n_i=2p_1\cdot(x-x_i)`$, and the line zeros are
   $`s_i=-\hat X_i/a_i`$. Lemma H1, the null field $`h`$, the identity
   $`\hat U_t^2=(1-t)\big[(1-t)\tilde V^2+2th\,\tilde V\cdot p_1\big]`$ and

   ```math
   \hat x_{0i}^2(\hat x+i\hat U_t)=\hat X_i-\hat U_t^2+i\big[-2(1-t)\hat b_i+t\,h\,a_i\big],\qquad \hat b_i=-\tilde V\cdot\hat n_i ,
   ```

   hold as written, with $`D`$-dimensional products. The extra component
   of $`\tilde V`$ enters only $`\tilde V^2`$ and $`\tilde V\cdot\hat n_i`$.
   - The amplitude $`c=\min(1,\hat d/\delta_1)`$ uses the distance
     $`\hat d`$ to the cusps in $`\mathbb R^{4+k}`$. It is 1-Lipschitz, as
     step 1 needs, and $`c>0`$ on all of $`\{m>0\}`$. This choice defines
     $`\Sigma_1`$ in $`D`$ dimensions.
   - The shrink uses $`|\hat V|`$ in $`\mathbb R^{4+k}`$.
2. *Lemmas H1 and H2 for every $`k`$.* Their inputs hold for every $`k`$
   with $`\rho\to\hat\rho`$ and the four-dimensional constants:
   - Lemma 5, $`-2V_j\cdot n_i\ge\kappa|D_j|\Psi_j+2\nu\hat\rho_j`$, and
     (H1) (GATE_6_PHASE 9.8);
   - Lemma 6, $`|V|^2\le\theta\hat B`$ (GATE_6_CONTOUR A.3);
   - the strips and Lemma 7 (A.5).

   The points that need checking:
   - *The frame weights* use $`\hat r=X-m^2`$. In the cusp case the ball
     is the ball of radius $`\delta_1`$ in $`\mathbb R^{4+k}`$. There
     $`|\hat r_j|\le\delta_1^2=4\times10^{-4}<\delta_0=0.025`$, so frame
     $`j+2`$ is off. A four-dimensional ball (a cylinder in $`m`$) would
     not give this.
   - *Next to $`L_i`$.* $`\{a_i=0,\ \hat X_i=0\}=L_i\times\{0\}`$, since a
     null vector orthogonal to $`p_1`$ is a multiple of $`p_1`$. So small
     $`a_i`$ and $`\hat X_i`$ force $`m`$ to be small too, and the case
     analysis next to the lines is the four-dimensional one.
   - *(M″).* In $`V_j\cdot p_1`$ the transverse term is
     $`\nu\hat y_\perp\cdot p_1=\nu y_\perp\cdot p_1`$. It is at most
     $`B_{1,j}\sqrt\rho\le B_{1,j}\sqrt{\hat\rho}`$, and zero in the frames
     of $`x_1`$ and $`x_2`$. So (M″) holds with $`\hat B`$ in place of
     $`B`$, and that implies (M′), hence (M).
   - *Along a closing edge* $`\hat X_k-\hat X_i=X_k-X_i`$ (the $`m^2`$
     cancels), and $`\hat\rho\ge|\xi\zeta D|-2\hat K_i`$.
   - *Near $`L_3`$, $`L_4`$,* $`\hat\rho_j\ge\rho_j=c_j\lambda^2`$. Next to
     $`L_{12}`$ the frames that are on contain $`p_1`$, as before.
   - *Outside the strips and balls,* step 3 reads
     $`\hat x_{0i}^2=q_i-\hat\rho_j`$. The change of frame in step 5 is
     $`\hat\rho_{j+1}=\alpha^2D_ju/D_{j+1}+2\alpha D_jy_\perp\cdot p_{j+1}/D_{j+1}+\hat\rho_j`$,
     with $`|y_\perp\cdot p_{j+1}|\le|p_{j+1}|B_j\sqrt{\hat\rho_j}`$. An
     internal review checked it at $`k=2`$ to $`2\times10^{-59}`$, and
     $`\hat X_{j+1}-\hat X_j=-\alpha D`$ to $`10^{-59}`$. The numbers of the
     proof are unchanged.
   - *The blend and outer zones* use (C1), and the inner field's share
     uses Lemmas 5 and 6 with $`\hat\rho`$. Lemma H2′ bounds $`c_{\rm out}`$
     below in every dimension. Sampled, it is 2.705 in $`D`$ against 2.7 in
     four dimensions (an internal review, 18 602 cone points, $`r`$ from 7 to
     400).
3. *Three strict signs for $`m>0`$.*
   - *$`\hat b_i>0`$ next to the cone.* Where $`|\hat r_i|\le\delta_0`$ and
     $`r\le R`$, one of the frames $`i-1,i,i+1`$ has weight 1 (H1). Lemma 5
     then gives $`-2\hat V\cdot\hat n_i\ge2\nu\hat\rho_j\ge2\nu m^2>0`$. For
     $`r>R`$ use (A) and the consequence of (C1) and (C2) in Appendix A.
   - *$`a_i\ne0`$ on the cone $`\hat X_i=0`$.* Where $`a_i=0`$, $`n_i`$ is
     orthogonal to $`p_1`$, so $`X_i\le0`$ and $`\hat X_i\le-m^2<0`$.
   - *$`h\,a_i<0`$ on the cone of $`x_i`$.* There $`s_i=0`$.
     - For $`m>0`$ the groups of zeros are strictly separated. This is
       Lemma H4's causal argument in $`\mathbb R^{1,3+k}`$: two null steps
       whose sum is null or zero are collinear, which forces $`\chi=0`$.
     - So $`s_*\ne0`$. With $`c>0`$ (item 1), $`h`$ has the sign that
       $`i`$'s group needs.
     - When the other group is empty, $`h=\pm h_0c`$, with that sign.
4. *The proof of (a)* then reads as in four dimensions, with these strict
   signs.
   - *The shrink.* Proposition 6 (3) for $`\lambda\hat V`$ is
     GATE_6_CONTOUR A.9 ("The family $`\lambda V`$"). Proposition 6 (1) is
     not stated for $`k\ge1`$; it follows from (A) and the consequence of
     (C1). Every condition it uses is monotone in $`\lambda`$.
   - *$`0\le t<1`$.* At a zero of the real part,
     $`|\hat X_i|\le(1-t)\hat K_i`$.
     - If $`h\,a_i\le0`$, the imaginary part is at most
       $`-2(1-t)\hat b_i<0`$.
     - If $`h\,a_i>0`$, the point is in $`\hat N_i`$, and Lemmas H1 and H2
       give at most $`-(1-t)\hat b_i<0`$.
   - *$`t=1`$.* A zero would lie on the cone with $`h\,a_i=0`$, which item 3
     excludes.

   So for $`m>0`$ the shrink and the straight homotopy meet no cone, for
   any $`t`$ in $`[0,1]`$. In four dimensions the zeros were on the edges
   and, at $`t=1`$, on $`L_{12}`$, $`L_3`$, $`L_4`$. In $`D`$ dimensions all
   of these lie in $`\{m=0\}`$, outside $`X`$.

   Properness is not part of (a). It comes from step 2 (the radial factor
   and $`U`$ bounded, $`m`$ bounded below on compact sets of $`X`$), with
   the continuity of step 1.

*Checks* (at $`k=1`$, which covers every $`k`$; criteria fixed before each
run):
- *On the cones.* 4 800 points of the $`D`$-dimensional cones, with $`m`$
  from $`10^{-6}`$ to $`10^{-1}`$ of the scale of the point:
  - $`\hat b_i>0`$ in the inner zone next to the cone (smallest
    $`1.9\times10^{-10}`$);
  - along $`\hat U_t`$, at the zero of the real part on the null line,
    $`-\operatorname{Im}/\text{scale}\ge4.3\times10^{-5}`$ for $`t\in[0,1]`$;
  - $`h\,a_i<0`$ at every cone point.
- *The margin (M) on $`\hat N_i`$*, next to $`L_{12}`$, $`L_3`$, $`L_4`$
  (transverse offsets $`10^{-14}`$ to $`10^{-6}`$; $`m`$ from $`10^{-3}`$ to 1
  times the offset): 626 points of $`\hat N_i`$, largest ratio
  $`2.6\times10^{-9}`$ (bound 1). At $`m=0`$: 189 points, $`2.3\times10^{-9}`$.
  - In double precision some of these points are not resolved. In exact
    arithmetic on the same inputs, 30 to 43 points per value of
    $`m/\text{offset}`$ have $`\hat X_i`$ off by more than 10 %, and 26 to
    30 have $`a_i`$ off by more than 10 %.
  - The signs of the $`a_j`$ are right everywhere, and about 420 resolved
    points remain.
  - The points spread along the lines ($`|s|`$ up to 45). 212 lie within
    $`\delta_1`$ of a cusp (the nearest at $`7.4\times10^{-5}`$), and 75 at
    $`r\ge2R`$.
- *An internal review* wrote its own $`D`$-dimensional field at 60 digits;
  it agrees with `field_extended` to $`2.2\times10^{-14}`$. Its criteria
  were fixed before it ran.
  - Next to $`L_{12}`$, $`L_3`$, $`L_4`$, with $`\lambda`$ down to
    $`10^{-12}`$ and offsets $`10^{-14}`$ to $`10^{-6}`$: see the table
    below. The worst point is on $`L_{12}`$, $`3.8\times10^{-4}`$ beyond
    $`x_2`$.

    | $`m/\text{offset}`$ | 0 | $`10^{-6}`$ | $`10^{-3}`$ | 1 | $`10^3`$ |
    | --- | --- | --- | --- | --- | --- |
    | points of $`\hat N_i`$ | 440 | 440 | 440 | 421 | 183 |
    | largest ratio | $`2.8\times10^{-9}`$ | $`2.8\times10^{-9}`$ | $`2.8\times10^{-9}`$ | $`2.8\times10^{-9}`$ | $`8.0\times10^{-10}`$ |

  - Next to the cusps (bases $`10^{-14}`$ to $`10^{-6}`$ from them): 161
    and 156 points, ratio at most $`7.1\times10^{-10}`$.
  - Next to the edges: 93 and 89 points, ratio at most $`1.3\times10^{-9}`$.
  - In all: 1 983 points of $`\hat N_i`$ at $`m>0`$, and 5 643 zeros of the
    real part for $`t`$ from 0 to 1. $`\operatorname{Im}<0`$ at every zero,
    and $`h\,a_i<0`$ at every base point.
  - No point of $`\hat N_i`$ in any of these tests lies closer than
    $`1.4\times10^{-4}`$ to a cusp. So the delicate regime at the cusps of
    the four-dimensional proof is covered by the argument only.
- *Record.* The first runs did not test the margin.
  - The survey of cone points (two runs) found no point of $`\hat N_i`$,
    and printed a pass with (M) untested.
  - The families of `margin_survey`, moved to $`D`$ dimensions, found 3
    points of $`\hat N_i`$, and 1 at $`m=0`$. Both runs failed the
    requirement of at least 100 points, which was set before them.
  - The run aimed at the null lines met that requirement.
  - An internal review found the description of these runs in the first
    draft inaccurate; the account above is the corrected one.

*Status.* Written out, and reviewed internally once, with corrections
applied. Lemmas H1 and H2 hold with $`\rho\to\hat\rho`$, the frame weights
in $`\hat r=X-m^2`$, the cusp balls in $`\mathbb R^{4+k}`$, and the
four-dimensional constants. $`c_{\rm out}`$, a numerical estimate at the
time of that review, is now bounded below by Lemma H2′.

*Scope.*
- This is a topological statement about classes; it uses no
  non-resonance. The faces of Proposition H (edges, lines, cusps, infinity,
  $`m=0`$) are not needed for it. The analytic results are still needed for
  the periods.
- It does not identify the class of $`K`$ with the corner chains. The
  propositions that do that (T′, T″, A′, A″, R, R′ and Lemma M) are proved
  for the reduced form, with the transverse angle integrated, not in $`X`$.
  A″ says so itself: at a fixed angle Lemma T2 does not apply. Lifting them
  to $`X`$ is not formal:
  - once a circle in $`y`$ makes $`\rho`$ complex, one turn carries
    $`(y,m)`$ to $`(-y,-m)`$;
  - the natural frame is $`X'=\{(x_0,\mu=m^2)\}`$, of which $`X`$ is an
    unramified double cover (all the chains here lie in
    $`\operatorname{Re}m>0`$ and push forward to $`X'`$).
- The identification of $`H^{\rm lf}`$ with the regularised homology needs
  non-resonance on a normal-crossings compactification of $`X`$. Lemma C
  below constructs one and gives it for $`p\notin\mathbb Z`$,
  $`2\eta\notin\mathbb Z`$. (The global resolved space of GATE_6_CLOSURE omits
  $`m`$, so it is not that compactification.)
- That the absolutely convergent integral over $`K`$ is the regularised
  pairing needs $`K`$ to be tame at the divisor. Lemma W and Proposition W (after Lemma O) give this
  for the solid chains of $`\tilde R`$, up to the faces listed there.

**Lemma C (a normal-crossings compactification of $`X`$).**

*Setting.* Let $`\mathbf X=(1,\,x_0^2-u^2,\,x_0,\,u)`$ be the embedding
vector of $`(x_0,u)`$, with $`u`$ the radial coordinate $`m`$ of Theorem L.
It lies on the smooth quadric $`Q=\{-\mathbf X^+\mathbf X^-+x^2-u^2=0\}\subset\mathbb P^6`$.
With $`\mathbf X_i=(1,x_i^2,x_i,0)`$ for the cusps,
$`\mathbf X\cdot\mathbf X_i=-\tfrac12\big((x_0-x_i)^2-u^2\big)`$. So the
complement of Theorem L is $`X=Q\setminus(T_1\cup\dots\cup T_4\cup T_\infty\cup Y)`$,
with:
- $`T_i=\{\mathbf X\cdot\mathbf X_i=0\}`$, the cones of the cusps;
- $`T_\infty=\{\mathbf X^+=0\}`$, a cone with vertex
  $`I=(0:1:0:\dots:0)`$;
- $`Y=\{u=0\}`$.

At infinity only $`I`$ and the four points $`[\mathbf X_{j+1}-\mathbf X_j]`$,
where the edges meet $`T_\infty`$, are special. In $`\mathbb P^5`$, by
contrast, all four cones share their leading quadric at infinity.
Hypotheses: both diagonals spacelike (so $`s,t\ne0`$ and $`s+t\ne0`$), and
the weight $`F=z^p`$.

1. *Where normal crossings fail.* The boundary has normal crossings except
   along the four edge lines $`\mathbf X_j\mathbf X_{j+1}`$ (the whole
   projective lines; $`L_{12}`$ is the edge $`(1,2)`$ continued) and at
   $`I`$. The cusps lie on the edges.
2. *A resolution.* Blow up $`I`$ and the four cusps. Then blow up the
   strict transforms of the four edges with weights $`(1,1,1,2)`$: 1 on the
   two transverse directions and on $`u`$, 2 across the edge.
   - The result $`\bar X`$ is smooth except along one curve in each edge
     divisor (the singular point of each fibre $`\mathbb P(1,1,1,2)`$), where
     it has the quotient singularity $`\tfrac12(1,1,1,1)`$.
   - Its boundary has normal crossings in the orbifold sense.
   - An ordinary (unweighted) blow-up of the edges does not give normal
     crossings, so the weights are needed.
3. *Exponents* (the order of the pulled-back form along each boundary
   divisor, with $`z=x_{02}^2x_{04}^2x_{13}^2/(x_{01}^2x_{03}^2x_{24}^2)`$):

   | Divisor | Exponent |
   | --- | --- |
   | $`T_1`$, $`T_3`$ / $`T_2`$, $`T_4`$ | $`-1-p`$ / $`-1+p`$ |
   | $`Y`$ | $`2\eta-1`$ |
   | $`T_\infty`$ | $`-2\eta`$ |
   | over each cusp | $`2\eta-1`$ |
   | over each edge | $`2\eta-1`$ |
   | over $`I`$ | $`3-2\eta`$ |

4. *Non-resonance.* The local system is non-trivial around every boundary
   divisor exactly when $`p\notin\mathbb Z`$ and $`2\eta\notin\mathbb Z`$ (the latter is
   automatic for $`0<\eta<\tfrac12`$).
   - Then the natural map $`H_5(X;\mathcal L)\to H^{\rm lf}_5(X;\mathcal L)`$
     is an isomorphism, by Aomoto–Kita's regularisation theorem (the
     stalks of $`Rj_*\mathcal L`$ vanish at the boundary).
   - On the orbifold charts the local cohomology is the $`\mathbb Z/2`$-invariant
     part of that of the smooth cover, on which $`\mathbb Z/2`$ acts freely off
     the boundary, so it vanishes too.
   - So the class of Theorem L has a unique regularisation. That its
     period equals $`\int_K\Omega`$ needs $`K`$ to be tame at the divisor:
     see Lemma W and Proposition W (after Lemma O).
   - On $`\bar X'=\bar X/\iota`$, $`\iota:u\mapsto-u`$ ($`\iota`$ lifts because
     every centre lies in $`\{u=0\}`$ and the cones are even in $`u`$), only
     $`Y'`$ is fixed pointwise. It gets the exponent $`\eta-1`$; the others
     keep theirs. The same condition suffices.
   - For single-valued weights ($`p\in\mathbb Z`$, e.g. $`F=1`$) the cones have
     trivial monodromy and the lemma gives nothing.

*Proof.*

1. *The locus.* Write the sections as $`\{\mathbf X\cdot V=0\}`$ with
   $`V\in\{\mathbf X_1,\dots,\mathbf X_4,I,U\}`$, $`U`$ the unit vector of
   $`u`$. A set $`S`$ of them fails to cross normally at $`P\in Q`$ exactly
   when $`P\in\operatorname{span}(V_S)`$ and $`P\perp V_S`$, that is, on
   $`\mathbb P(\operatorname{rad}\operatorname{span}V_S)`$.
   - The Gram matrix has $`\mathbf X_i\cdot\mathbf X_{i\pm1}=0`$,
     $`\mathbf X_1\cdot\mathbf X_3=-s/2`$, $`\mathbf X_2\cdot\mathbf X_4=-t/2`$,
     $`\mathbf X_i\cdot I=-\tfrac12`$ and $`U\cdot U=-1`$, with $`U`$
     orthogonal to the rest. Its determinant is proportional to
     $`st(s+t)`$.
   - So for $`s,t\ne0`$ and $`s+t\ne0`$ the radicals are:
     - $`\mathbf X_i`$ and $`I`$, the vertices;
     - $`\operatorname{span}(\mathbf X_i,\mathbf X_{i+1})`$, the edge, for
       adjacent pairs;
     - $`\mathbf X_{i+1}-\mathbf X_i`$ for $`\{\mathbf X_i,\mathbf X_{i+1},I\}`$,
       which lies on the edge.
   - Every other subset has radical 0, and adding $`U`$ changes nothing.
   - Adjacent cones are tangent along their whole edge, with or without
     $`Y`$.
   - With $`s+t=0`$ (possible only for a planar square, never with both
     diagonals spacelike) $`T_\infty`$ is a combination of the cones, and a
     conic at infinity is added.
   - Singular confirms the locus for two squares with rational vertices
     ($`t/s=1`$ and $`4`$).
2. *Local forms.* All hold on all of $`\mathbb C^5`$, up to a common factor
   $`-\tfrac12`$.
   - *Next to a cusp $`x_j`$*, in the frame coordinates
     $`(\alpha,\beta,y_\perp)`$ of $`x_j`$ and $`u`$, with
     $`q=|y_\perp|^2+u^2`$, the divisors are $`T_j=D_j\alpha\beta-q`$,
     $`T_{j-1}=D_j(\alpha+1)\beta-q`$, $`T_{j+1}=D_j\alpha(\beta-1)-q`$ and
     $`Y=u`$.
     - $`D_j=(x_{j+1}-x_{j-1})^2`$ is the diagonal joining $`x_j`$'s two
       neighbours: $`t`$ at $`x_1`$ and $`x_3`$, $`s`$ at $`x_2`$ and $`x_4`$.
     - Rescaling $`(y_\perp,u)`$ by $`\sqrt{D_j}`$ makes the model the one
       with $`D_j=1`$, so it holds for every square. It was checked exactly
       at all four cusps of the square with $`t/s=4`$.
   - The opposite cone equals $`D'(\beta-1)`$ on the edge $`(j,j+1)`$ and
     $`-D'(\alpha+1)`$ on $`(j-1,j)`$. It meets each open edge only at the
     far cusp, so the open edges are covered.
   - *At $`I`$*, in the chart $`\mathbf X^-=1`$:
     $`T_\infty=a^2-b^2-c^2-d^2-u^2`$ and $`Y=u`$.
   - *Where an edge meets infinity*, with $`x_j`$ at the origin and
     $`x=p_j+Bf+ce_3+de_4`$ ($`f`$ null, $`p_j\cdot f=\tfrac12`$):
     - $`T_j=-\mathbf X^-/2`$ and
       $`T_{j+1}=(-\mathbf X^-+\mathbf X^+\mathbf X^-+c^2+d^2+u^2)/2`$;
     - $`T_\infty=\mathbf X^+`$ and $`Y=u`$;
     - the other two cones do not vanish there.

     $`T_\infty`$ is a coordinate along the edge. This was checked for all
     four edges.
3. *The resolution.*
   - The five points are disjoint. After their blow-up the four strict
     transforms of the edges are disjoint.
   - The weighted centre is intrinsic: $`I_1=I_E`$, $`I_2=I_E^2+(T_j')`$,
     with $`I_E`$ the ideal of the edge. $`T_{j+1}'`$ gives the same
     filtration, so the local blow-ups glue.
   - Singular checks normal crossings in all 31 final charts: 22 next to a
     cusp, 5 at $`I`$, 4 where an edge meets infinity. It computes the
     exponents from the orders of the pulled-back factors and of the
     Jacobian (on the cover, in the orbifold charts).
   - Next to the cusps no saturation is needed: the bad loci are empty
     in all edge charts.
   - The three controls fail as they must:
     - the unresolved model, along the edges;
     - the cusps blown up without the edges, along the edges;
     - an ordinary blow-up of the edges, along a 3-dimensional locus.
4. Non-resonance follows from the table. $`\blacksquare`$

*Scope.*
- $`H_5=H^{\rm lf}_5`$ is intrinsic to $`X`$, so the null lines $`L_3`$, $`L_4`$
  (not in the locus) need not be blown up for it.
  - If a regularisation is computed on a space where they are blown up, as
    in Lemma N, their divisors' exponents enter: $`2\eta+1\mp2p`$ with
    weights $`(1,1,1,2)`$ (that is, $`2\eta\mp2p`$ modulo the integers), and
    $`2\eta+1\mp p`$ for an ordinary blow-up.
  - Lemma C's $`\mathbb Z/2`$ points (on the edges) are separate from Lemma N's
    (on the null lines).
- Still open outside Lemma C:
  - the tameness of $`K`$, reduced by Lemma P to that of $`\tilde R`$.
    Proposition W gives it for the solid chains of $`\tilde R`$ for
    $`-1<p<0`$, continued in $`p`$ as
    $`\langle\operatorname{reg}K,\Omega\rangle=\int_{K'}\Omega`$. Proposition
    W′ gives the faces, $`C_{\rm tube}`$ and $`F_0`$, with six rows argued.
    Corollary D (after Proposition F) gives the tameness of $`K`$ directly,
    without the reduction or W′'s table, on Lemma S′'s range;
  - the chain-level completion of the reduced-space propositions. Lemma
    P's hypotheses (i) and (ii) are now given by Proposition P′, Lemma A‴
    and Lemma O for both edge pieces, with the quarter claim of part 2 of
    R proved at real base points and, under three added conditions, at
    complex ones (Lemma Q). The faces at $`\beta=0`$ are kept in
    $`\tilde R`$;
  - weights other than $`z^p`$. Proposition F gives their periods for
    GATE_6_BOUNDS Lemma 3's class with a strip wider than $`2\pi+4e`$ plus
    Proposition H's margin, superposed from powers. There is no
    regularisation for them as such.

*Record* (criteria fixed before each run):
- The first prediction for step 1 counted nine components; there are five,
  because the cusps lie on the edges.
- Two runs stopped on Singular syntax before computing anything.
- In the first controls, a saturation that returns an ideal was indexed as
  a list. That can only produce a false failure; the passes were rerun
  after the fix.
- Reviewed internally, with corrections:
  - the general argument of step 1;
  - the hypothesis $`s+t\ne0`$;
  - the normalisations of the local forms;
  - the comparison theorem as used;
  - the scope of the $`L_3`$, $`L_4`$ remark;
  - the ordinary-blow-up control.

**Lemma P (the reduced chains lift to $`X'`$).** Let $`X'`$ be the quotient
of $`X`$ by $`m\to-m`$, with coordinates $`(x_0,\mu)`$, $`\mu=m^2`$. Let
$`E`$ be the complexified 3-space spanned by the square and $`n`$ its unit
normal in four dimensions. Write $`x_0=x_\parallel+\nu n`$ with
$`x_\parallel\in E`$, and put $`\sigma=\nu^2+\mu`$, so that
$`x_{0i}^2-\mu=(x_\parallel-x_i)^2-\sigma`$. The orthogonal group of $`n`$ and
the extra dimensions fixes the square. Its quotient of $`X'`$ is the
reduced space $`Z=\{(x_\parallel,\sigma)\}`$, of complex dimension 4. Use
the $`D`$-dimensional measure $`(\pi^\eta/\Gamma(\eta))\,\mu^{\eta-1}d\mu`$
(the same as $`(2\pi^\eta/\Gamma(\eta))\,m^{2\eta-1}dm`$).

1. *The fibre.* Over $`\sigma\ne0`$ the fibre that the reduced chains need
   is the segment
   $`s_\sigma:\ \nu=\sqrt\sigma\,t,\ \mu=\sigma(1-t^2),\ -1\le t\le1`$.
   - It does not depend on the sign of $`\sqrt\sigma`$ ($`t\to-t`$).
   - Its ends lie in $`\{\mu=0\}`$.
   - It collapses into $`\{\mu=0\}`$ as $`\sigma\to0`$.
2. *Its weight.* $`d\nu\wedge d\mu=d\nu\wedge d\sigma`$, and the segment
   carries
   $`c_\eta\,\sigma^{\eta-1/2}d\sigma`$, $`c_\eta=\pi^{\eta+1/2}/\Gamma(\eta+\tfrac12)`$,
   which is 1 at $`\eta=0`$. The invariants $`x_{0i}^2-\mu`$ are functions
   on $`Z`$.
3. *Reduced coordinates.* In the frame of a cusp, let $`\kappa`$ be the
   component of $`x_\parallel`$ along the transverse direction in $`E`$.
   - For any centre $`\kappa_c`$, put $`\kappa-\kappa_c=\sqrt\rho\cos\vartheta`$
     and $`\sigma=\rho\sin^2\vartheta`$. Then
     $`\sigma^{\eta-1/2}d\kappa\,d\sigma=\rho^\eta\sin^{2\eta}\vartheta\,d\rho\,d\vartheta`$,
     up to the branches of the powers.
   - So the reduced forms are $`c_\eta`$ times the push-forward of the form
     of $`X'`$ along the segments, before the angle is integrated. This
     covers Proposition T′ (centre 0, $`\rho=|y_\perp|^2+\mu`$) and corner 2
     of Proposition T″ (centre $`b\sqrt{T/(T+1)}`$).
   - For centre 0 the segments at fixed $`\rho`$, over
     $`0\le\vartheta\le\pi`$, make up the disc
     $`y_\perp=\sqrt\rho\,v`$, $`\mu=\rho(1-|v|^2)`$, $`|v|\le1`$.
4. *Monodromy.* One turn of $`\sigma`$ around 0 reverses $`s_\sigma`$, and
   $`\mu^{\eta-1}`$ gains $`e^{2\pi i\eta}`$. The product,
   $`-e^{2\pi i\eta}=e^{2\pi i(\eta-1/2)}`$, is the monodromy of
   $`\sigma^{\eta-1/2}`$. One turn of $`\rho`$ maps the disc to itself
   ($`v\to-v`$), with the factor $`e^{2\pi i\eta}`$ of $`\rho^\eta`$.
5. *The lift.* Let $`C`$ be a chain in $`Z`$, with the angle as one of its
   coordinates, whose interior avoids $`\sigma=0`$ and the reduced divisors.
   Its lift $`\tilde C`$ (the segments over its points) is a locally finite
   chain in $`X'`$, with
   - $`\int_{\tilde C}\Omega=c_\eta\int_C\Omega_Z`$;
   - $`\partial\tilde C=\widetilde{\partial C}`$ plus chains in $`\{\mu=0\}`$.
     That set is not in $`X'`$, so in locally finite homology those
     chains are at infinity.

   The lift does not depend on the frame. Pieces written in different
   frames glue when their faces agree in $`Z`$, angle included, not only
   after the average.

*Proof.*
1. Algebra.
2. $`d\mu=d\sigma-2\nu\,d\nu`$. The integral of $`\mu^{\eta-1}`$ along
   $`s_\sigma`$ is $`\sigma^{\eta-1/2}B(\tfrac12,\eta)`$, and
   $`\pi^\eta B(\tfrac12,\eta)/\Gamma(\eta)=c_\eta`$.
3. The Jacobian of $`(\rho,\vartheta)\mapsto(\kappa,\sigma)`$ is
   $`\sqrt\rho\sin\vartheta`$, and
   $`\sigma^{\eta-1/2}=\rho^{\eta-1/2}\sin^{2\eta-1}\vartheta`$.
4. $`\sqrt\sigma\to-\sqrt\sigma`$, and $`\log\mu`$ gains $`2\pi i`$.
5. Fubini, and the boundary of a family of segments. $`\blacksquare`$

*Which steps lift.*
- *Chain identities that lift as they stand:*
  - Proposition T′ (Theorem T's $`Q=A\times A\times\ell+\partial K`$);
  - corner 1 of T″;
  - parts 1 and 2 of A″;
  - part 1 of R and of R′ (the keyhole is $`(1-e^{2\pi ip})`$ times the
    lips minus the circle);
  - the Lemma T2 steps in the table after A″.
- *Chain identities that need a centre other than 0* (the reason the lemma
  is stated over $`Z`$): corner 2 of T″, part 3 of A″, and part 2 of R
  (the $`b`$-, $`\lambda`$-, $`\alpha`$- and $`c`$-charts). On a corner-2 disc
  $`\alpha`$, $`x_{01}^2-\mu`$ and $`x_{02}^2-\mu`$ vary with the angle, so
  those points are not on the disc centred at 0 over their own base point.
- *Statements about integrals only, not yet chain identities:*
  - Proposition A′;
  - Lemma M (Morera and Fubini);
  - part 3 of R (domination);
  - the Cauchy steps at the chart interfaces;
  - "the two differ by a chain on which the form is holomorphic in
    $`\beta`$".
- *Faces inside $`X'`$ that the reduced identities leave out*, and that a
  chain identity must account for (Proposition P′: as separate chains of
  $`\tilde R`$):
  - the side faces of Lemma M's sweeps;
  - the vertical sweeps at the chart interfaces;
  - the faces of the edge pieces at $`\beta=0`$;
  - $`F_0`$.

  Every holomorphic 5-form vanishes on them, but they are chains.

*Theorem L in $`X'`$.* $`\pi:X\to X'`$ is an unramified double cover, so
$`\pi_*`$ is a chain map. The form is a pull-back: on principal branches,
with $`\operatorname{Re}m>0`$,
$`m^{2\eta-1}dm=\tfrac12\mu^{\eta-1}d\mu`$. $`\pi_*K`$ is the lift of the
reduced keyhole chain built with Lemma S′'s keyholes, with the keyhole
radius taken as a function of $`(\beta,\rho,\kappa)`$.

*Consequence (conditional).* Assume:
- (i) the passage from Lemma S′'s keyholes to those of A″, R and R′ is
  written as a locally finite chain in $`X'`$ (ledger item 1);
- (ii) the integral-only steps above are completed to chain identities in
  $`Z`$, with the faces they leave out.

Then, as locally finite chains in $`X'`$,

```math
\pi_*(K+F_0)=\sum_{c}\tilde A_c+\tilde R+\partial W .
```

- $`\tilde A_c`$ is the lift of the regularised local chain at the corner
  $`c`$ (that of Theorem T at a near end, of Proposition T″ at a far end).
  It is closed for the model integrand. For the full integrand the near-end chain's tails meet
  $`x_{04}^2=0`$ (see the first constraint above and GATE_6_PROOF part 13, item 5). The decomposition must
  therefore be restated with Proposition A″'s tube-local corner chains, which are closed only together with
  $`\tilde R`$ (run 41, GATE_6_PROOF section 6). Its period is
  - $`P_c/(e^{2\pi i\eta}-1)^2`$ at a near end;
  - $`(P^{(1)}_c+P^{(2)}_c)/((e^{4\pi i\eta}-1)(e^{2\pi i\eta}-1))`$ at a
    far end;

  each plus terms with fewer factors, where the $`P`$ are the periods of
  the lifted tori. The tori themselves are not twisted cycles for
  $`\eta\ne0`$: their circles carry $`e^{2\pi i\eta}`$ in $`X'`$ too.
- $`\tilde R`$ consists of chains with at most one circle, and of chains on
  which every holomorphic 5-form vanishes.
- By Lemma C, for $`p\notin\mathbb Z`$ and $`2\eta\notin\mathbb Z`$, the class
  is the same in $`H_5`$ and $`H^{\rm lf}_5`$.

*Periods.* The integrals of the pieces add up to the integral over the
reduced keyhole chain, by the reduced identities and Fubini on the lift.
Two things remain:
- Equating that with $`\int_K`$ needs the absolute integrability of the
  reduced keyholes (item 1).
- Lemma P does not remove the tameness question. It reduces the tameness
  of $`K`$ to that of $`\tilde R`$ at $`K`$'s ends outside the tubes: at
  infinity, along the cone of $`x_3`$, and at $`\rho\to0`$. The lifted
  corner chains meet only $`\{\mu=0\}`$. Those ends are treated by
  Lemma W and Proposition W (after Lemma O).

*What this settles.* The local system along the lifts (ledger item 6):
items 1 to 4.

*What it does not settle.*
- Hypotheses (i) and (ii), which are given below by Proposition P′,
  Lemma A‴ and Lemma O, for both edge pieces.
  - The quarter claim of part 2 of R is proved at real base points, in
    Proposition P′'s checks, and at complex ones by Lemma Q.
  - It needs $`R_y\ge R_xR_Y`$, and at complex base points
    $`R_x\le0.1`$, $`R_x^2A_1\le R_Y`$, $`c_1\ge2.4R_Y`$.
- The tameness of $`\tilde R`$ at $`K`$'s ends, and the part played by
  $`F_0`$ and the faces at $`\beta=0`$: Propositions W (solid chains) and W′
  (faces, $`C_{\rm tube}`$, $`F_0`$). Six rows of W′ are argued rather than
  checked. Corollary D, after Proposition F, gives the tameness of $`K`$,
  and of $`\tilde R`$ as a sum, without them.
- Proposition H (a) in $`D`$ dimensions: now written out, after Theorem L.
- Item 7 at $`\eta\ne0`$:
  - for weights holomorphic on a strip, stated for the $`\tilde A_c`$ in
    Lemma T3;
  - for weights holomorphic only near the segment, Lemma T4 gives the
    compact identity at each corner, but not $`\tilde A_c`$;
  - part 5 of T3, the caps included, is proved for small $`R_r`$ (part 6).

  Both lemmas were reviewed internally, with corrections. No explicit
  $`R_0`$ is given, and the conclusion does not need one (part 6).
- Weights other than $`z^p`$: Proposition F, for the weights of
  GATE_6_BOUNDS Lemma 3 with a strip wider than $`2\pi+4e`$ plus
  Proposition H's margin (the benchmark weights and the three-loop
  weight). It gives an identity of periods over the same chains,
  superposed from the identities for powers on two lines. There is no
  class identity for them as such.

*Checks* (`twisted_cycle.transverse_segment_checks`; criteria fixed before
the run, in the test):
- The constant $`c_\eta`$ agrees to $`10^{-22}`$ at three $`\eta`$ and three
  $`\sigma`$, two of them complex. This is a consistency check: it is a Beta
  integral.
- The Jacobian of item 3 agrees to $`10^{-40}`$ at complex points.
- The monodromy of item 4 agrees to $`10^{-39}`$.
- At complex $`b`$, $`Y`$ the points of the corner-2 chain lie on the
  segments over $`Z`$, and its two invariants are exact, to $`3\times10^{-38}`$.
- Over one corner-2 disc $`\alpha`$ varies by a relative 1.14. This is the
  check that shows the disc centred at 0 does not carry the chain.

*Record.*
- A first draft stated the lift only for the disc centred at 0, and drew
  more from it. An internal review found:
  - that the disc does not carry corner 2 of T″, part 3 of A″ or part 2 of R;
  - that it listed A′ among the chain identities;
  - that it left out the faces inside $`X'`$ and $`F_0`$;
  - that it wrote the class identity unconditionally, with the tori as if
    they were classes;
  - that it claimed the tameness of $`K`$ no longer arises.

  The statement above is the corrected one.
- That draft's own check tested only the push-forward of the measure along
  the disc. Its first run failed at $`\eta=0.1`$, by $`2.5\times10^{-4}`$, the
  same in all nine cases. The cause was the quadrature at the rim, not the
  identity. The second run, with the rim singularity removed, agreed to
  $`10^{-31}`$.
- The review also checked:
  - the moments symbolically;
  - the monodromy of the disc to $`10^{-39}`$;
  - the far-invariant bound of Proposition T′ on the whole lifted disc
    (largest $`|r-1|/\delta(R)`$ sampled: 0.86 at $`R=0.05`$).

*A failed assembly, recorded.* A first draft went further. It claimed
that in this frame the local propositions give the target formula of
GATE_6_PROOF section 6 directly, that items 4 and 6 of the ledger were no
longer needed, and that the corner chains continue to $`\eta\ne0`$ by a
5-chain in $`U\subset\mathbb C^4`$. An internal review rejected those
claims:
- the local propositions live in the reduced space, not in $`X`$;
- non-resonance was quoted for a space that is not a compactification of
  $`X`$;
- the continuation used a space with no $`\eta\ne0`$ local system;
- the tear argument was in the four-dimensional frame;
- the face $`F_0`$ was missing.

The theorem above is what survived, after a second pass.

**Lemma J (chains on which every holomorphic top form vanishes).** Let
$`Y`$ be a complex manifold of dimension $`n`$, and $`c`$ a real
$`n`$-chain given by a piecewise smooth map $`\psi`$. Suppose that at almost
every point the image of the tangent space spans a complex subspace of
dimension less than $`n`$. Then $`\psi^*\Omega=0`$ for every holomorphic
$`n`$-form $`\Omega`$, with coefficients in any rank-one local system.

*Proof.* $`\Omega`$ is complex $`n`$-linear and alternating.
$`\blacksquare`$

Two cases are used.
- *(J1) Faces over a lower-dimensional base set.* Take a holomorphic map
  with one-dimensional fibres onto a $`k`$-dimensional base, and a chain made
  of fibre pieces over a real set $`S`$ of dimension $`k-1`$. Its complex
  span is at most $`(k-1)+1<k+1`$. Neither linearity nor a real base is
  needed.
  - In $`Z`$ ($`n=4`$) the base is $`(\beta,\kappa,\sigma)`$.
  - In $`X'`$ ($`n=5`$) the lift adds only the kernel of $`X'\to Z`$, so the
    span is at most $`3+1<5`$.
  - This is Lemma S, item 1, in general form.
- *(J2) Side faces of a sweep holomorphic in the radial coordinate.* Let a
  step be $`\Phi(D_R\times C_0)`$ with $`\Phi`$ holomorphic in the radial
  coordinate $`a`$. On $`\Phi(D_R\times\Gamma)`$, with $`\Gamma`$ a face of
  $`C_0`$ of real dimension $`n-2`$, the span is at most $`1+(n-2)`$.
  - This holds for Lemma M's $`\phi_a`$, and for the charts of part 2 of R in
    which the fibre is fixed ($`b`$, $`\lambda`$, $`\alpha`$ and $`c`$).
  - In the charts of part 1 of R (radial $`\beta`$) the map at a fixed angle
    is holomorphic only in $`\sqrt\beta`$. There J2 holds on the slit disc,
    and the chain closes across the slit only with the whole range of the
    angle (Lemma P, item 4).

**Proposition P′ (Lemma P's hypotheses, reduced to one chain).** Assume
the hypotheses of Lemma P, of Propositions A″, R, R′, T′ and T″, and of
Lemma M, with $`A_1`$ satisfying Lemma M's third condition. Then:

1. *The passage.* At every real base point, the keyhole of Lemma S′ is
   homotopic, in the $`\alpha`$-line minus the zeros, to the fibre used
   downstream. That fibre is the keyhole of R or R′ outside the tubes and
   A″'s loop $`H`$ inside them, joined along the tube boundaries. So
   $`K=K'+\partial\big(\bigcup_bE_b\big)+V`$, with $`E_b`$ the 2-chain swept by
   the homotopy and $`V`$ vertical (J1).
   - *Why a homotopy is needed.* With twisted coefficients, winding numbers
     alone do not give a twisted 2-chain; Pochhammer loops are a
     counterexample. The homotopy stays in a region free of zeros. The joined
     fibre bounds $`(D^R\setminus T)\cup(D^H\cap T)`$, with $`T`$ the tubes in
     the $`\alpha`$-line and $`D^R`$, $`D^H`$ the regions bounded by R's
     keyhole and by $`H`$. The centres of the tubes are $`\alpha_2`$ and
     $`\alpha_4`$, and $`H`$'s disc excludes the other zeros.
   - *The join is not across one base hypersurface.* In the $`\alpha`$-line,
     $`H`$ is the vertical line
     $`\operatorname{Re}\alpha=\alpha_2+0.7143(\alpha_3-\alpha_2)`$. It meets
     the tube around $`(2,3)`$ exactly when $`\rho<1.4\beta(1-\beta)R_y`$,
     and then it also leaves it. The joining arcs of
     $`|\alpha-\alpha_2|=R_y`$ subtend $`13.7^\circ`$, $`88.8^\circ`$,
     $`138.2^\circ`$, $`171.8^\circ`$ at
     $`\rho/(\beta(1-\beta)R_y)=1.39,\ 1.0,\ 0.5,\ 0.1`$.
2. *The integral-only steps are chain identities in $`Z`$,* apart from the
   passage across the tube boundaries.
   - Each is $`\Phi(D_R\times C_0)`$ with $`\Phi`$ holomorphic in the radial
     coordinate: Lemma M's $`\phi_a`$, the interface map, or the radius
     $`\tilde R/(1-\beta)`$ of part 1 of R. Its boundary is the circle term,
     the segment term and the side faces $`\Phi(D_R\times\partial C_0)`$,
     which are J2 faces.
   - *The Cauchy steps at the chart interfaces* need no chain at complex
     radial values. Each region is regularised separately, and the two side
     faces over an interface are kept in $`\tilde R`$ without cancelling.
     - $`\tilde R`$ is then closed as a sum ($`\partial\partial=0`$); its
       pieces are not closed one by one.
     - So in the list "faces that a chain identity must include" above,
       *include* means *account for*, as separate chains of $`\tilde R`$.
     - Each region's disc must avoid the divisors up to its own interface
       face. The hypotheses of each region give this.
   - *Part 3 of R and Proposition A′ need no completion.* Part 3 concerns a
     piece of $`K'`$ with no circle; its domination is a statement about its
     period, that is, the tameness of $`\tilde R`$. A′ checks the leading
     coefficient of the whole edge piece.
   - *The faces.*
     - Lemma M's side faces (J2).
     - The interface sweeps: J1 at real radial values, J2 otherwise.
     - The faces at $`\beta=0`$, and $`F_0`$.
     - Real-base faces (J1) over:
       - the boundary between parts 1 and 3, where the fixed $`r_0`$ of part
         1 of R′ meets the capped radius;
       - the changes of tube radius at $`\beta=R`$ and $`\beta=1-R_b`$;
       - the outer boundaries, where the radial coordinate is $`R_x`$.
     - The fixed circle of part 1 of R′ belongs to the fibres. The other
       edge piece ($`-T<\beta<0`$) is the same by relabelling (Lemma O).
   - *Local finiteness.* The sweeps lie in the complement, by the
     hypotheses above. Their ends lie in the divisors, in $`\{\mu=0\}`$, or
     at infinity ($`\alpha\to\infty`$, $`\rho\to\infty`$).

*The chain $`C_{\rm tube}`$* (written in Lemma A‴ below, for the edge
piece $`0<\beta<1`$; Lemma O gives the other). It lies on the boundaries of the tubes around
$`(2,3)`$ and $`(3,4)`$, and joins $`H`$ to R's lips and circles. Part 2 of
R refers to it ("the two differ by a chain on the tube boundary") but did
not write it.
- *Where it occurs.* With the present $`H`$ it occurs wherever
  $`\rho<1.4\beta(1-\beta)R_y`$. The same holds for the tube around
  $`(3,4)`$ for $`b\ge R_x`$; for $`b<R_x`$ the $`c`$-chart writes the join
  out.
- *Why it matters.* It is not vertical, and the form does not vanish on
  it.
- *Its regularisation.* Next to the corners its points are fixed in the
  fibre coordinates of R′ (part 1) and of R's $`b`$-chart (part 2). So it
  is regularised by Lemma T2, with one circle and J2 side faces; next to
  the near corner only after the transverse average (Lemma A‴, item 4).
- *A simpler route, not taken.* Take $`H`$ as the keyhole in $`x`$: the lips along
  $`(0,1)`$ and a fixed small circle round 0, as part 2 of R′ already
  does. Then the fibres inside and outside the tubes share their lips, and
  $`C_{\rm tube}`$ is confined to thin zones where a circle straddles a tube
  boundary.

*Consequence.* With $`C_{\rm tube}`$ (Lemma A‴), Lemma P's decomposition
holds as locally finite chains in $`X'`$ for both edge pieces (the piece
$`-T<\beta<0`$ by Lemma O). It uses the quarter claim of part 2 of R,
proved below at real base points, and at complex ones by Lemma Q:

```math
\pi_*(K+F_0)=\sum_c\tilde A_c+\tilde R+\partial W .
```

Here $`\tilde R`$ is closed as a sum of chains with at most one circle and
chains on which every holomorphic 5-form vanishes. The tameness of
$`\tilde R`$ is Proposition W for its solid chains and Proposition W′ for
its faces, with some rows argued. The absolute integrability of the
downstream keyholes remains.

*Checks* (criteria fixed before each run):
- *The quarter claim of part 2 of R, first run.* R's circle was tested
  against the other zeros at 48 000 real base points:
  $`0.001\le\beta<1`$, $`\rho`$ from $`10^{-9}`$ to $`10^2`$, outside the
  regions of part 1.
  - Parameters: $`T=1.7`$, $`R_Y=0.02`$, $`r_0=0.002`$, $`R_x=0.1`$, the cap
    $`R_x^2R_Y/5`$, and small tubes.
  - Wherever a point of the circle lies outside both tubes, its radius is
    at most 0.157 of the distance to the nearest other zero (claim:
    1/4). No violation.
  - Control: without the cap there are 1951 violations, up to 171 times.
  - Inside the tubes the circle would enclose other zeros (ratio up to
    $`3\times10^4`$). That is why A″'s $`H`$ is used there.
- *That run took $`A_1=1`$, which Lemma M's third condition excludes.* The
  condition needs $`A_1>1.09`$ at $`T=1.7`$; an internal review found the
  error.
  - With $`A_1=1`$ the claim fails at $`T=4`$, 10 and 30. The largest ratios
    are 0.271, 0.292 and 0.301, at $`\alpha_4`$ in the $`\lambda`$-chart,
    with the circle straddling the tube around $`(3,4)`$. The ratio never
    reaches 1, so no other zero is enclosed.
  - With $`A_1`$ at Lemma M's minimum the review found no violation for
    $`T`$ from 0.6 to 30 (largest ratio 0.20). That run went down to
    $`\beta`$ and $`b`$ of $`10^{-6}`$, with samples next to the edge
    $`(3,4)`$ and next to the tube boundary of $`(2,3)`$, and 512 points per
    circle.
  - Wherever R's circle enters the tube around $`(2,3)`$ (about 5 600 base
    points per parameter set), A″ was available:
    $`\rho<2\beta(1-\beta)R_y`$, and the tube bound is below 1.
- *The quarter claim of part 2 of R, at real base points, proved*
  (reviewed internally, with corrections).
  - *Setting.* Take a real base point of the edge piece $`0<\beta<1`$
    outside the charts of part 1 of R′, with $`b=1-\beta`$ and
    $`\nu=\rho/\beta`$. The parameters of R and R′ are:
    - $`A_1\ge1`$ with Lemma M's third condition;
    - $`c_1>2R_Y`$, Lemma M's first condition;
    - $`r_0(1+A_1)\le R_Y/5`$, so $`r_0\le R_Y/10`$;
    - the cap $`R_x^2R_Y/5`$ of part 3;
    - $`R_b\ge R_x`$ (Lemma A‴) and $`R_y\ge R_xR_Y`$;
    - at complex base points also $`R_x\le0.1`$, $`R_x^2A_1\le R_Y`$ and
      $`c_1\ge2.4R_Y`$ (Lemma Q).
  - *Zeros and circle.* In $`u_3=x_{03}^2`$ the other zeros are
    $`-\nu`$ ($`x_{02}^2`$), $`-b-\nu`$ ($`x_{01}^2`$) and
    $`u_4=b(\alpha_4-\alpha_3)`$ ($`x_{04}^2`$), all real and at most 0.
    R's circle is $`|u_3|=r`$, with $`r=r_0(b^2+\nu)`$ in part 2 and
    $`r=\min(r_0(b^2+\nu),R_x^2R_Y/5)`$ in part 3.
  - *Tubes.* The tube around $`(2,3)`$ is $`|u_3+\nu|<\rho_t`$, with
    $`\rho_t=\tilde R`$ for $`\beta<R`$, $`bR_y`$ in the middle and
    $`b^2R_Y`$ for $`b<R_b`$. The tube around $`(3,4)`$ is
    $`|u_3-u_4|<b^2R_Y`$.
  - *Claim.* Outside the tube around $`(2,3)`$, $`r\le\nu/4`$. Outside the
    tube around $`(3,4)`$, or wherever $`P=\nu/b^2>A_1`$ with $`b<R_x`$,
    $`r\le|u_4|/4`$.
    - Since all three zeros lie on the negative axis, "a point of the
      circle outside the tube" is the point $`u_3=+r`$.
  - *Proof, the zeros of $`x_{02}^2`$ and $`x_{01}^2`$.* Outside the tube
    $`\nu\ge\rho_t-r`$, so $`r\le\nu/4\le(b+\nu)/4`$ once $`5r\le\rho_t`$.
    That holds in each region:
    - in the $`b`$-chart ($`b<R_x`$, $`P\le A_1`$),
      $`r=b^2r_0(1+P)\le b^2R_Y/5=\rho_t/5`$;
    - where $`P>A_1`$ (the $`\lambda`$-chart, and part 3 with $`b<R_x`$),
      directly: $`r\le r_0\nu(1+1/P)\le2r_0\nu\le\nu/4`$;
    - in part 3 with $`\beta\ge R`$ and $`b\ge R_x`$, $`r\le R_x^2R_Y/5`$,
      and $`R_x^2R_Y\le\min(bR_y,b^2R_Y)`$ there, because
      $`R_y\ge R_xR_Y`$ and $`R_b\ge R_x`$;
    - next to the near corner, outside part 1 ($`\nu\ge\nu_1`$),
      $`r\le R_x^2R_Y/5\le\nu_1/4`$.
  - *Proof, the zero of $`x_{04}^2`$.*
    - In the $`b`$-chart, with $`U=u_3/b^2`$, outside the tube
      $`|U_4|\ge R_Y-r_0(1+P)\ge\tfrac45R_Y\ge4r_0(1+P)`$.
    - *Where $`P>A_1`$.*
      - Lemma M's base coordinate is exactly $`c=-u_4/b^2`$. With $`v`$
        the transverse position ($`|v|^2=\rho`$) and $`v_*=bk\,e`$,
        $`k=\sqrt{T/(T+1)}`$, the identity
        $`(T+1)|v-v_*|^2/\big(b^2(T+1-b)\big)=-u_4/b^2`$ is polynomial
        (sympy reduces the difference to 0).
      - So $`c\ge(\sqrt{\beta P}-k)^2\ge(\sqrt{(1-R_x)P}-k)^2`$, since
        $`\sqrt{(1-R_x)P}\ge k`$ for $`P>A_1`$.
      - Put $`g(P)=(\sqrt{(1-R_x)P}-k)^2-4r_0(1+P)`$. Lemma M's third
        condition gives $`\sqrt{(1-R_x)A_1}>k+\sqrt{c_1}`$, so
        $`g(A_1)>c_1-\tfrac45R_Y>0`$ by the first.
      - $`g`$ increases for $`P\ge A_1`$:
        $`g'\ge(1-R_x)\sqrt{c_1}/(k+\sqrt{c_1})-4r_0`$. Here
        $`4r_0\le0.4R_Y<0.2c_1\le(1-R_x)\sqrt{c_1}/2`$, using $`c_1<1`$
        (Lemma M's fourth condition) and $`R_x\le\tfrac12`$.
      - So $`r\le b^2r_0(1+P)\le b^2c/4=|u_4|/4`$ at every such base
        point, whether the circle is in the tube or not.
    - In part 3 with $`b\ge R_x`$, outside the tube
      $`|u_4|\ge b^2R_Y-r\ge4r`$, since $`R_x^2R_Y\le b^2R_Y`$.
    - Next to the near corner, outside part 1,
      $`|u_4|\ge b^2R_Y-r`$ with $`b>1-R`$, far above $`4r`$.

    $`\blacksquare`$
  - *Sharpness.* $`1/4`$ is not attained. At $`R_Y=0.02`$, $`R_x=0.1`$ the
    largest ratio is 0.228, just past $`b=R_x`$ on the boundary of the
    tube around $`(3,4)`$. It tends to $`1/4`$ only as $`R_Y,R_x\to0`$:
    0.248 at $`R_Y=10^{-4}`$, $`R_x=10^{-3}`$.
  - *In the charts of part 1 of R′* the circle is $`|u_3|=r_0`$, and
    $`r_0\le\tilde R/5`$ (part 1 of R′) gives a quarter there too. Where
    Lemma A‴ invokes the claim ($`s\ge1.4`$) the ratio is at most 0.18.
  - *Complex base points*: Lemma Q, after this proposition. It needs
    three added conditions; reviewed internally, with corrections.
- *Checks of the proof* (criteria fixed before each run).
  - *Internal review's check.*
    - Coverage: about $`4.9\times10^7`$ real base points per $`T`$ and
      parameter set, for $`T`$ from 0.3 to 100, including every region of
      part 3, with points next to both tube boundaries. It tests
      $`u_3=+r`$ exactly, cross-checked against circles of 256 points.
    - With $`R_y=R_xR_Y`$ the largest ratio rises with $`T`$ from 0.166
      to 0.228, with no violation (semi-analytic supremum 0.2283).
    - It also passed with $`R_b=0.2`$, and at $`R_Y=10^{-4}`$,
      $`R_x=10^{-3}`$ (0.248).
    - Controls, which fail as they should: $`A_1=1`$ gives 0.272 to 0.311;
      $`R_y=R_xR_Y/2`$ gives 0.395.
  - *The draft's own check* passed: largest ratio 0.219, control 0.259 to
    0.279. The review found three faults in it:
    - it skipped part 3 with $`b<R_x`$ and $`\lambda\ge R_x`$ as if it were
      the $`\alpha`$-chart; that region holds the control's worst case;
    - its $`R_y=0.02`$ is not admissible for A″ near $`b=R_b`$;
    - its grid was coarse.
  - *Record.*
    - The draft's first run failed the identity part of its own second
      criterion, by 0.16 to 0.27, because it put the edge $`(3,4)`$ at
      $`v_*=bk\sqrt\beta`$. The second run corrected $`v_*`$, with the
      criteria unchanged.
    - The internal review also found that the draft called the bound
      sharp at fixed parameters, and justified $`g'>0`$ wrongly. It also
      found that the hypothesis $`R_y\ge R_xR_Y`$ was missing, and that
      the ratio $`1/3`$ of part 1 of R′ with $`r_0=\tilde R/4`$
      conflicted with that proof's "a quarter".

*Record.* A first draft of this proposition concluded that Lemma P holds
without hypotheses (i) and (ii). An internal review found four problems:
- the join between $`H`$ and R's keyhole is not across a base hypersurface
  (the tube boundary cuts the fibres), so $`C_{\rm tube}`$ is missing;
- $`E_b`$ was argued from winding numbers, which is not enough with twisted
  coefficients;
- the check's $`A_1`$ was not admissible;
- the list of faces was incomplete.

The statement above is the corrected one.

**Lemma Q (the quarter claim at complex base points).** Keep the setting
of the quarter claim of part 2 of R (Proposition P′'s checks), and add:
- $`R_x\le0.1`$;
- $`R_x^2A_1\le R_Y`$;
- $`c_1\ge2.4R_Y`$, or Lemma M's sweep is affine (cut-off 1) wherever
  $`c_0\le2.4R_Y`$;
- $`(1-\delta_Q)/(1+\delta_Q)\ge4r_0`$, with $`\delta_Q`$ of Lemma Q″ (for part 1 only; it follows from (C7) of [GATE_6_CHAIN](GATE_6_CHAIN.md), see the proof).

The set at $`T=1.7`$, $`R_Y=0.02`$, $`c_1=0.05`$, $`R_x=0.1`$,
$`A_1=1.2`$, $`A_3=2.2`$, $`Y_{\max}=0.5`$, $`r_0=R_Y/11`$ meets every
condition.

*Base points.* Lemma T2's chains are the whole closed disc of the radial
coordinate times the fibre. The complex base points that carry R's
circle are:
- part 1: $`|\beta|\le R`$ and $`|\rho|\le R\nu_1`$, with $`\nu`$, $`n`$,
  $`\vartheta`$ real (at fixed angle a slit disc in $`\sqrt\beta`$);
- the $`b`$-chart of part 2 ($`P\le A_1`$, $`c\ge c_1`$): $`|b|\le R_x`$;
- the $`\lambda`$-chart ($`P\ge A_1`$): $`|\lambda|\le R_x`$ with
  $`b=\lambda/P`$, so $`|b|\le R_x/P`$.

The joins of $`C_{\rm tube}`$ (Lemma A‴) lie in these discs. Part 3 has real base points; the $`\alpha`$-chart at complex
$`\alpha`$ is Lemma Q″. The $`c`$-chart
($`c\le c_1`$) carries $`H`$, or a small circle round $`x=0`$, not R's
circle, and is outside this lemma. Lemma Q′, after this lemma, treats it.

$`P`$ and $`\vartheta`$ are real except on Lemma M's interface sweep in the
$`b`$-chart. There the base point is $`v=v_0+\chi(\phi_b(v_0)-v_0)`$:
- $`v_0`$ is real, with $`P_0=|v_0|^2`$ and $`c_0=|v_0-ke|^2`$;
- $`0\le\chi\le1`$ is the cut-off;
- $`\phi_b(v_0)=(ke+s(v_0-ke))/\sqrt{1-b}`$, with
  $`s=\sqrt{(T+1-b)/(T+1)}`$;
- the radius $`r_0(1+P_0)`$ of the circle is carried along.

The lips are real, $`U\ge r_0(1+P)`$, except near their ends, which
Lemma M moves; there $`\operatorname{Re}U\ge0`$.

*Statement.* At all these base points:
- R's circle stays within a quarter of the distance to the other zeros;
- the lips stay at least $`|U_4|`$ (real lips) or $`0.6|U_4|`$ (moved
  ends) from the zero $`U_4`$ of $`x_{04}^2`$.

Here $`U_4=-c(b)`$, with

```math
c(b)=\frac{T+1}{T+1-b}\,\big(\sqrt{1-b}\,v-ke\big)\cdot\big(\sqrt{1-b}\,v-ke\big),\qquad k=\sqrt{T/(T+1)},
```

the bilinear square. It is Lemma M's base coordinate continued to complex
$`b`$, and equals the real case's $`c`$ through the polynomial identity.
For real $`v=\sqrt P(\cos\vartheta,\sin\vartheta)`$ it is
$`(T+1)\big((w-k\cos\vartheta)^2+k^2\sin^2\vartheta\big)/(T+1-b)`$, with
$`w=\sqrt{(1-b)P}`$. With $`\theta_T=(T+1)/(T+1+R_x)`$, the bounds are:

```math
P\ge A_1:\quad |c(b)|\ge\theta_T\big(\sqrt{(1-R_x)P}-k\big)^2\ge4r_0(1+P),\qquad\cos\arg c\ge0.68;
```

```math
b\text{-chart}:\quad |c(b)|\ge\theta_T\Big((1-|s-1|)\sqrt{c_0}-\big|\sqrt{1-b}-1\big|\sqrt{P_0}\Big)^2\qquad\cos\arg c\ge0.6,
```

and $`c(b)=c_0`$ exactly where $`\chi=1`$. In both cases
$`|c(b)|\ge4r_0(1+P_0)`$.

*Proof.*
- *Part 1.* For complex $`\beta`$ in the disc:
  - the zero of $`x_{02}^2`$ is $`u_3=-\nu`$, real;
  - that of $`x_{01}^2`$ is at $`|u_3+\nu|=|1-\beta|\ge1-R`$;
  - that of $`x_{04}^2`$ is at distance at least $`(1-\delta_Q)/(1+\delta_Q)`$, by Lemma Q″.

  On the $`\rho`$-disc with $`\beta=n\rho`$, the zero of $`x_{02}^2`$ is
  $`u_3=-1/n`$, real and at least $`\nu_1`$ in modulus. So
  $`r_0\le\tilde R/5`$ gives a quarter as at real points. The zero of $`x_{04}^2`$ is covered by the last condition of the list. That condition follows from (C7):
  since $`\max_b(T+1-b)b\ge T`$, it gives $`(1-\delta_Q)-r_{\max}(1+\delta_Q)>1.4R_Y`$, so $`(1-\delta_Q)/(1+\delta_Q)>0.7R_Y\ge4r_0`$ (as $`r_0\le R_Y/10`$).
- *Part 2, the zeros of $`x_{02}^2`$ and $`x_{01}^2`$.*
  - In the $`b`$-chart $`x_{02}^2=-b(1-b)(U+P)`$ exactly. So its zero
    $`U=-P`$ and the tube $`|U+P|<R_Y`$ do not move with $`b`$, and the
    real proof applies.
  - Lemma M's sweep is cut off away from them, by its fourth condition.
  - The zero of $`x_{01}^2`$ is at $`U=-P-1/b`$, of modulus at least
    $`1/R_x-A_1`$.
  - The $`\lambda`$-chart is the same in $`V=U/P`$.
- *Part 2, the zero of $`x_{04}^2`$, where $`P\ge A_1`$ (the
  $`\lambda`$-chart).*
  - Put $`z=1-b`$, with $`|z-1|=\varepsilon\le R_x`$. Then
    $`\operatorname{Re}\sqrt z\ge\sqrt{1-\varepsilon}`$ and
    $`|\operatorname{Im}\sqrt z|\le\varepsilon/(2\sqrt{1-\varepsilon})\le0.528\varepsilon`$.
  - With $`X=w-k\cos\vartheta`$:
    $`\operatorname{Re}X\ge\sqrt{(1-R_x)P}-k>\sqrt{c_1}`$, by Lemma M's
    third condition.
  - $`Y=k\sin\vartheta`$ is real, so $`|X\pm iY|\ge\operatorname{Re}X`$
    and $`|X^2+Y^2|\ge(\operatorname{Re}X)^2`$. With
    $`|T+1-b|\le T+1+R_x`$ this gives the first inequality.
  - Put $`G(P)=\theta_T(\sqrt{(1-R_x)P}-k)^2-4r_0(1+P)`$.
    - $`G(A_1)>c_1/1.1-0.8R_Y>0`$.
    - $`G'\ge\theta_T(1-R_x)\sqrt{c_1}/(k+\sqrt{c_1})-4r_0>0.409c_1-0.2c_1>0`$.
    - This uses Lemma M's conditions only.
  - *The lips.*
    - $`|b|\le R_x/P`$, so $`|\operatorname{Im}X|\le0.528R_x/\sqrt{A_1}`$.
    - Hence
      $`t=|\operatorname{Im}X|/\operatorname{Re}X<0.528R_x/\sqrt{2A_1R_Y}<0.374`$,
      by $`R_x^2A_1\le R_Y`$ and $`A_1\ge1`$.
    - Then $`\tan|\arg(X^2+Y^2)|\le2t/(1-t^2)<0.87`$, and
      $`|\arg(T+1-b)|\le\arcsin(R_x/(T+1))\le0.1002`$.
    - So $`|\arg c|<0.82`$.
    - For real $`U\ge0`$, $`|U+c|\ge|c|`$. Where $`\operatorname{Re}U\ge0`$,
      $`|U+c|\ge\operatorname{Re}c\ge0.68|c|`$.
    - The moved end $`V=A_3-1+q\lambda`$ has $`\operatorname{Re}V\ge0`$
      when $`A_3-1\ge R_x/A_1`$.
- *Part 2, the zero of $`x_{04}^2`$, in the $`b`$-chart.*
  - Write $`\delta=\sqrt{1-b}-1`$. Then

    ```math
    \sqrt{1-b}\,v-ke=(1+\chi(s-1))(v_0-ke)+(1-\chi)\,\delta\,v_0 .
    ```

    Its bilinear square is $`F_+F_-`$, with $`F_\pm=Z_1\pm iZ_2`$.
  - Since $`v_0-ke`$ and $`v_0`$ are real, their $`\pm`$ combinations have
    moduli $`\sqrt{c_0}`$ and $`\sqrt{P_0}`$. So
    $`|F_\pm|\ge(1-|s-1|)\sqrt{c_0}-|\delta|\sqrt{P_0}`$.
  - $`|s|^2\le1/\theta_T`$, which gives the bound.
  - The moduli are small:
    - $`|\delta|=|b|/|1+\sqrt{1-b}|\le|b|/(1+\sqrt{0.9})\le0.514|b|`$;
    - $`|s-1|\le0.514|b|/(T+1)\le0.0514`$;
    - $`|\delta|\sqrt{P_0}\le0.514R_x\sqrt{A_1}\le0.514\sqrt{R_Y}`$, by
      $`R_x^2A_1\le R_Y`$ and $`P_0\le A_1`$.
  - *Where $`c_0\ge2.4R_Y`$:*
    - the bound is at least
      $`(0.9486\sqrt{2.4}-0.514)^2R_Y/1.1\ge0.830R_Y`$;
    - $`4r_0(1+P_0)\le0.8R_Y`$;
    - so the ratio is at most 0.97.
  - *Where $`c_0<2.4R_Y`$:* $`\chi=1`$ by the added condition.
    - Then $`\sqrt{1-b}\,v-ke=s(v_0-ke)`$, and $`c(b)=c_0\ge c_1>2R_Y`$;
    - so the ratio is below 0.4.
  - *The lips.*
    - The relative perturbation in $`F_\pm`$ is at most
      $`0.514/(0.9486\sqrt{2.4})\le0.35`$.
    - The two unperturbed arguments cancel.
    - So $`|\arg(F_+F_-)|\le2(\arcsin0.0514+\arcsin0.35)\le0.82`$, and
      $`|\arg c|\le0.92`$, $`\cos\arg c\ge0.6`$.
    - On the affine part $`c=c_0>0`$.
    - The end $`U=A_3-(1-b)P`$ has $`\operatorname{Re}U\ge A_3-(1+R_x)A_1>0`$
      (Lemma M).
  - *The tube around $`(3,4)`$.*
    - R's circle never meets it in the $`b`$-chart, since
      $`c\ge c_1>2R_Y`$.
    - At complex $`b`$ its boundary exists only in the $`c`$-chart, as
      $`|1-x|=c/R_Y`$ with $`c`$ real.

$`\blacksquare`$

*Checks* (criteria fixed before each run).
- `test_quarter_claim_at_complex_base_points` (`twisted_cycle.quarter_complex_c`,
  `quarter_complex_c_from_vectors`).
  - The closed form against explicit Minkowski vectors: 40 random points,
    $`|b|\le0.1`$, $`T\in\{0.3,1.7,10\}`$, relative tolerance
    $`10^{-10}`$.
  - The bound and the claim for $`P\ge A_1`$ at $`T=1.7`$, $`R_Y=0.02`$.
  - The control $`A_1=1`$ at $`T=10`$ breaks Lemma M's third condition
    and fails, as required.
- `test_quarter_claim_b_chart_with_the_sweep`.
  - $`T=1.7`$ with the set above; $`\chi\in\{0,\tfrac12,1\}`$;
    $`|b|\le R_x`$; reference points with $`P_0`$ from $`10^{-3}`$ to
    $`A_1`$ and $`c_0\ge c_1`$.
  - The bound holds, and $`c=c_0`$ where $`\chi=1`$.
  - Largest ratio: 0.47 ($`\chi=0`$), 0.36 ($`\chi=\tfrac12`$), 0.29
    ($`\chi=1`$). Smallest $`\cos\arg c`$: 0.91.
  - In the $`\lambda`$-chart ($`q`$ down to $`10^{-8}`$) the bound for
    $`P\ge A_1`$ holds.
  - Control: $`R_Y=10^{-4}`$ with $`R_x=0.1`$, $`A_1=1`$, so
    $`R_x^2A_1=100R_Y`$. Ratio 41.7: it fails, as required.
- The draft's own check.
  - Closed form: $`9\times10^{-16}`$ on 300 points.
  - Eight parameter sets with $`P\ge A_1`$, $`T`$ up to 100: largest
    ratio 0.368, smallest $`\cos\arg c`$ 0.886.
  - Control $`A_1=1`$: up to $`3\times10^4`$ at $`T=100`$. At $`T=0.3`$
    and at $`T=1.7`$ with $`R_Y=10^{-3}`$, $`A_1=1`$ is admissible, so
    those rows do not test the control.
- Internal review (its own vectors and grids, $`T=0.6`$, 4, 30).
  - $`U_4+c(b)\equiv0`$ in sympy with $`b`$ complex.
  - $`2\times10^{-15}`$ against 30-digit vectors at 3000 points.
  - $`b`$-disc on 11 radii, $`P`$ to $`10^8`$: largest ratio 0.367.
  - $`\lambda`$-chart: 0.341.
  - Over every cut-off profile: at most 0.905, and 0.39 on the affine
    part.
  - Control ($`T=30`$, $`A_1=k^2/(1-R_x)`$): $`1.1\times10^3`$, failing as
    required.
  - Without $`R_x^2A_1\le R_Y`$ ($`R_Y=10^{-3}`$, $`10^{-4}`$):
    - for $`P>A_1`$ no violation (at most 0.31), but the lip constant
      0.68 fails (smallest cosine 0.15);
    - in the $`b`$-chart $`c(b)`$ vanishes on the disc (ratio up to
      $`1.8\times10^9`$).
  - $`c_1\ge2.4R_Y`$ is sufficient, not shown necessary: with
    $`c_1=2.05R_Y`$ no violation was found.

*Record.*
- The draft's argument for the zero of $`x_{04}^2`$ outside the tube
  around $`(3,4)`$ was not valid.
  - It took $`|U-U_4(b)|\ge R_Y`$ "with the boundary continued
    analytically" and said the real argument "never used reality".
  - No region definition gives that.
  - The internal review replaced it with the bound along the sweep, which
    needs the third added condition.
- The draft attached $`R_x^2A_1\le R_Y`$ to the case $`P>A_1`$, where it
  only fixes the lip constant; the $`b`$-chart needs it.
- The draft listed circles where the base points are discs, and called
  $`P`$ and $`\vartheta`$ real on Lemma M's sweep.
- Constants:
  - 0.527 is replaced by 0.528, since
    $`\varepsilon/(2\sqrt{1-\varepsilon})=0.52705\varepsilon`$ at
    $`\varepsilon=0.1`$;
  - $`|\arg(T+1-b)|`$ is bounded by $`\arcsin(R_x/(T+1))`$, not
    $`R_x/(T+1)`$;
  - the draft's term $`-0.289R_x^2P`$ is not needed, since $`Y`$ is real.
- Two of the review's pre-set criteria failed:
  - its closed-form tolerance ($`2.4\times10^{-10}`$ against $`10^{-10}`$),
    from cancellation in its float64 evaluation of the repository
    formula; at 30 digits the difference is 0;
  - the constant 0.527.
- The second test's control first used $`A_1=0.75`$, below the setting's
  $`A_1\ge1`$; it gave 87.5. It was rerun at $`A_1=1`$ with the criterion
  unchanged.

**Lemma Q′ (Lemma M's chart next to $`(3,4)`$ at complex base points; run 43).** Take the $`c`$-chart of
Lemma M: $`0<c\le c_1`$, $`\vartheta'`$ real, and now $`|b|\le R_x`$ complex. Its fibre is:
- the loop $`H`$ (the circle through 1 with centre 0.3), cut at $`|1-x|=c/Y_{\max}`$;
- the joining arcs on that circle;
- for weights that are not entire, the two lips of $`(r_s,1-c/Y_{\max})`$ and the circle $`|x|=r_s`$ round 0;
- beyond the cut, the two lips, moved with $`b`$ as the segment
  $`Y=Y_{\max}+\tau\,(Y_{\rm end}(b)-Y_{\max})`$, $`0\le\tau\le1`$, with the branches $`\log(1/x)\pm i\pi`$ of
  the real lips.

The $`c`$-chart region proper is the part of this fibre outside the tube around $`(3,4)`$,
$`|1-x|\le c/R_Y`$ (`twisted_cycle._x34_fibre`). The bounds below hold on the whole of it, which is harmless.
The part inside the tube, after A″ part 3's Cauchy steps, is $`(0,R_Y)\times\ell\cup B`$ in $`(b,Y,x)`$, where $`c`$
is complex at complex $`b`$. It is covered by Lemma T4 part 1, corner 2. That bound uses only $`|1-x|\le2`$, so it
holds for $`|x|\le1`$, the arcs $`B`$ included. At the set below it gives $`\bar q_2=0.79<1`$ and
$`\bar\Delta=1.542`$.

Here $`Y=Y_2=c/(1-x)`$, $`U=Y-c`$, $`Y_{\rm end}(b)=A_3+c-\Phi(b)`$ is the end $`\alpha/b=A_3`$ of the lips, and

```math
k=\sqrt{\tfrac{T}{T+1}},\quad s(b)=\sqrt{\tfrac{T+1-b}{T+1}},\quad
\Phi(b)=k^2+2ks\sqrt c\cos\vartheta'+cs^2,\quad P(b)=\frac{\Phi(b)}{1-b}.
```

In this chart (twisted_cycle._x34_integrand)

```math
-\frac{x_{02}^2}{b}\propto W=(1-b)\big(U+P(b)\big),\qquad
x_{01}^2\propto u_1=-(1-b)\big(b\,(U+P(b))+1\big),
```

the zero of $`x_{03}^2`$ is $`x=0`$ ($`Y=c`$) and that of $`x_{04}^2`$ is $`x=\infty`$ ($`Y=0`$). Put

```math
\varepsilon(c)=\frac{R_x(1.028\,k\sqrt c+c)}{T+1},\qquad
E(c)=\frac{\varepsilon(c)+R_x(k+\sqrt c)^2}{1-R_x},\qquad
\bar P=\frac{(k+\sqrt{c_1})^2+\varepsilon(c_1)}{1-R_x},\qquad q=R_x\,(A_3+2c_1+\bar P).
```

Assume Lemma M's four conditions, $`Y_{\max}\le A_3-A_1`$, $`R_x\le0.1`$, and

- (Q′1) $`\sqrt{c_1}<k`$ and $`(k-\sqrt{c_1})^2-E(c_1)\ge c_1/2+R_Y`$;
- (Q′2) $`q<\sqrt{1-R_x^2/(T+1)^2}`$;
- (Q′3) $`A_3\ge(k+\sqrt{c_1})^2+\varepsilon(c_1)+c_1/2`$.

Then for every $`|b|\le R_x`$ and every point of the fibre:
1. $`\operatorname{Re}P(b)\ge c/2+R_Y`$, so $`|U+P(b)|\ge R_Y`$ and $`|W|\ge(1-R_x)R_Y`$. The zero of
   $`x_{02}^2`$, $`x=P/(P-c)`$, lies outside the closed unit disc.
2. $`|b\,(U+P)|\le q<1`$, so $`|u_1|\ge(1-R_x)(1-q)`$. The zero of $`x_{01}^2`$,
   $`Y_*=c-P(b)-1/b`$, has $`|Y_*|\ge1/R_x-c_1-\bar P>A_3+c_1`$, while $`|Y|\le A_3+c`$ on the whole fibre.
3. On the moved segment $`\operatorname{Re}Y>c`$, so $`x\notin(-\infty,0]\cup\{\infty\}`$ and the branches
   $`\log(1/x)\pm i\pi`$ continue holomorphically.
4. The argument $`(U+P)(T+1-b)/\big(T(1+b(U+P))\big)`$ of the second logarithm stays off $`(-\infty,0]`$:
   its argument is less than $`\pi/2+\arcsin q+\arcsin(R_x/(T+1))\le\pi`$ in modulus.

So the fibre integral $`H(b)`$ of Lemma M is holomorphic on $`|b|\le R_x`$, the form is $`b^{2\eta-1}`$ times
it, and Lemma T2 applies to the $`c`$-chart with complex $`b`$. At Lemma Q's admissible set ($`T=1.7`$,
$`R_Y=0.02`$, $`c_1=0.05`$, $`R_x=0.1`$, $`A_1=1.2`$, $`A_3=2.2`$, $`Y_{\max}=0.5`$) the margins, in Arb at 128
bits, are: (Q′1) 0.1553; $`q=0.3459`$; (Q′3) 1.132; $`1/R_x-c_1-\bar P-(A_3+c_1)=6.541`$; the bound in 4 is
1.961.

*Proof.*
- *The identities.* Substitution; checked exactly in sympy and against `_x34_integrand` (relative
  $`10^{-15}`$ at 2000 points).
- *1.* $`P(b)-P(0)=\big(\Phi(b)-\Phi(0)\big)/(1-b)+\Phi(0)\,b/(1-b)`$, with
  $`\Phi(b)-\Phi(0)=2k\sqrt c\cos\vartheta'(s-1)-cb/(T+1)`$. Since $`s-1=-\big(b/(T+1)\big)/(1+s)`$ and
  $`\operatorname{Re}s\ge\sqrt{1-R_x/(T+1)}\ge\sqrt{0.9}`$, $`|s-1|\le0.514\,R_x/(T+1)`$. So
  $`|\Phi(b)-\Phi(0)|\le\varepsilon(c)`$, and with $`\Phi(0)=|ke+\sqrt c\,e^{i\vartheta'}|^2\le(k+\sqrt c)^2`$,
  $`|P(b)-P(0)|\le E(c)`$. Also $`P(0)\ge(k-\sqrt c)^2`$. Now $`(k-\sqrt c)^2-c/2`$ decreases in $`c`$ for $`\sqrt c<2k`$ and
  $`E(c)`$ increases, so (Q′1) at $`c_1`$ gives $`\operatorname{Re}P(b)\ge c/2+R_Y`$ on $`0<c\le c_1`$. On the
  closed unit disc of $`x`$, $`\operatorname{Re}U\ge-c/2`$: this holds on $`H`$, the joining arcs, the inner
  lips and the small circle. On the moved segment, $`\operatorname{Re}U\ge0`$, by part 3. So
  $`\operatorname{Re}(U+P)\ge R_Y`$. The zero of $`x_{02}^2`$ is outside the unit disc because
  $`|P|>|P-c|`$ exactly when $`\operatorname{Re}P>c/2`$.
- *2.* $`|P(b)|\le\big(\Phi(0)+\varepsilon\big)/(1-R_x)\le\bar P`$. On the inner fibre $`|Y|\le Y_{\max}<A_3`$.
  On the segment $`|Y|\le\max(Y_{\max},|Y_{\rm end}|)`$, and
  $`|Y_{\rm end}|\le A_3+c-\Phi(0)+\varepsilon\le A_3+c`$, because $`\Phi(0)\ge(k-\sqrt c)^2\ge E\ge\varepsilon`$
  by (Q′1). So $`|U+P|\le A_3+2c_1+\bar P`$, and $`|b(U+P)|\le q`$. Then
  $`|Y_*|\ge1/|b|-c-|P|`$, and (Q′2) gives $`1/R_x>A_3+2c_1+\bar P`$.
- *3.* $`\operatorname{Re}Y`$ is at least the smaller of $`Y_{\max}`$ and
  $`\operatorname{Re}Y_{\rm end}\ge A_3+c-(k+\sqrt c)^2-\varepsilon\ge c+c_1/2`$ (Q′3), and $`Y_{\max}>c_1\ge c`$.
  $`x=1-c/Y`$ is real and $`\le0`$ only for real $`Y\in(0,c]`$.
- *4.* At $`b=0`$ the argument is $`(U+P)(T+1)/T`$, with $`\operatorname{Re}(U+P)>0`$, on the principal branch.
  Its argument is the sum of $`\arg(U+P)\in(-\pi/2,\pi/2)`$, $`-\arg(1+b(U+P))`$ with modulus at most
  $`\arcsin q`$, and $`\arg(1-b/(T+1))`$ with modulus at most $`\arcsin(R_x/(T+1))`$. Each depends continuously on
  $`b`$, and the sum stays below $`\pi`$ by (Q′2), so it never reaches the cut.
- *Holomorphy.* On the fibre every factor of the integrand is holomorphic in $`b`$ and bounded away from 0, by
  1 to 4. Near the inner end, the small circle and $`H`$ do not depend on $`b`$. The moved segment is affine in
  $`\tau`$ and holomorphic in $`b`$, with $`dx=c\,dY/Y^2`$. By 3, $`\operatorname{Re}Y\ge\min(Y_{\max},c+c_1/2)\ge c_1/2`$
  there, so $`|dx/dY|\le4c/c_1^2`$ and $`|x|=|Y-c|/|Y|`$ is bounded below. So the integrand is dominated uniformly
  in $`|b|\le R_x`$ by a constant times $`c^{\eta-1}`$, and Lemma M applies. (A first draft bounded $`|dx/dY|`$ by
  $`1/c`$, which gives $`c^{\eta-2}`$ and is not integrable; corrected after review.)
  $`\blacksquare`$

*Scope.*
- The conditions are explicit. As $`R_x\to0`$, (Q′1) tends to Lemma M's fourth condition and (Q′2), (Q′3) hold
  trivially, so for every $`T`$ at which Lemma M's conditions hold there is an admissible $`R_x>0`$. Shrinking
  $`R_x`$ conflicts with no other condition (run 41).
- The two reported settings fail: at $`T=0.3`$ with $`R_x=0.1`$, (Q′1) fails ($`E`$ is crude there), and at
  $`T=10`$ the choice $`A_1=1.4`$ breaks Lemma M's third condition.
- For weights that are not entire, item 4 also bounds the excursion of $`\operatorname{Im}L`$ on the fibre. That
  bound is weak. Measured (internal review): $`\max|\operatorname{Im}L|=\pi+1.003`$ on the whole fibre at complex
  $`b`$, and $`\pi+0.24`$ on the moved lips, within Proposition F's $`\pi+1.04`$. For $`z^p`$, items 1 to 3 alone
  give holomorphy. Item 4 identifies the principal logarithm used in the code with the continued branch.
- Redundancies: (Q′3) follows from Lemma M's third condition with $`c_1<Y_{\max}\le A_3-A_1`$; the bound on
  $`|Y_*|`$ in 2 follows from $`|b(U+P)|\le q<1`$.

*Checks (run 43; criteria fixed before the runs).* An internal review (review 44) accepted the lemma with one
change, now made (the domination on the moved segment). It re-derived the identities, reproduced every margin in
Arb, and found no counterexample in $`2.4\times10^6`$ samples and 625 local optimisations at the set. Its worst
cases: $`|U+P|/R_Y\ge13.84`$, $`|b(U+P)|/q\le0.669`$, $`|\arg Z|\le1.121`$ against the bound 1.961, and
$`\operatorname{Re}Y-c\ge0.450`$ on the moved lips.
- 1 (identities): exact.
- 2 (conditions, Arb): pass, with the margins above.
- 3 (200 000 sampled points, with $`b`$ weighted to the boundary of the disc): smallest $`|U+P|/R_Y=14.05`$;
  $`\operatorname{Re}P(b)`$ above its bound everywhere; smallest $`|Y-Y_*|=7.89`$ against the bound 6.54.
- 4 (controls): with $`c_1=0.3`$, which breaks (Q′1), $`|U+P|/R_Y`$ goes down to 0.088, as required. But it
  fails already at $`b=0`$: it tests Lemma M's fourth condition, not the extension to complex $`b`$. The review found
  no violation on the actual fibre for any $`c_1`$ below Lemma M's own threshold (0.1999 at $`T=1.7`$), so the
  complex-$`b`$ part of (Q′1) cannot be controlled this way. (Q′1) is conservative: it uses
  $`\operatorname{Re}U\ge-c/2`$ on the whole disc, while on $`H`$, $`\operatorname{Re}U\ge-0.286c`$. The
  registered control $`R_x=0.4`$ did not fail: no zero of $`u_1`$ meets the fibre there, because (Q′2) is
  sufficient, not necessary. That control does not test anything. A zero first meets the moved lips at
  $`R_x\approx0.5`$.
- 5 (end to end): the whole fibre integral, the moved lips included, gives segment = circle over
  $`e^{4\pi i\eta}-1`$ to $`1.1\times10^{-15}`$ at $`\eta=0.3,0.15`$ and $`p=-0.3,0.2,0.45`$, over a window of $`c`$
  from 0.005. So the moved lips do not spoil holomorphy. This tests holomorphy only: a wrong chain or a wrong branch
  that is still holomorphic would pass.
  - At $`R_x=0.6`$ the construction stops: the code's guard, $`\operatorname{Re}Z\le0`$ for the second
    logarithm's argument $`Z`$, is triggered on the moved lips.
  - Computed through the cut anyway (post hoc), the identity fails, though weakly ($`1.4\times10^{-4}`$ and
    $`8.3\times10^{-4}`$).

**Lemma Q″ (complex base points in the $`\alpha`$-chart and in part 1 of Propositions R and R′).** Let both
diagonals be spacelike, $`c=2\sqrt{T(T+1)}`$, and $`F=z^p`$.

1. *The $`\alpha`$-chart of Proposition R, part 2.* Let $`A_1\ge1`$, $`A_3>A_1`$, and let $`(b'',\tau,\vartheta)`$ be
   real, in the chart's region ($`b''<1/A_3`$ where $`\tau\le A_1b''`$; $`\tau<1/A_3`$ where $`\tau>A_1b''`$), and
   $`|\alpha|\le R_x`$ complex. Put $`b_3=b''\alpha`$, $`e=R_x/A_3`$, $`g=A_1/A_3`$ and
   ```math
   B_{\min}=\Big(\sqrt{T+1}-\frac{\sqrt{TA_1}}{A_3}\Big)^2,\qquad
   D_{\max}=e\big(1+g(1+e)\big)+\frac{c\sqrt{A_1}}{A_3}\,\frac{e}{1+\sqrt{1-e}} .
   ```
   If $`B_{\min}>D_{\max}`$, $`R_x(1+ge)<1`$, $`g(1+e)<1`$ and
   $`\operatorname{Arg}_A=\arcsin(ge)+\arcsin(R_x(1+ge))+\arcsin(D_{\max}/B_{\min})+\arcsin(ge/(1-g))<\pi/2`$, then
   no propagator vanishes, and $`|x_{04}^2/\alpha|\ge B_{\min}-D_{\max}`$. The weight $`\zeta`$ is $`\zeta_0\varrho_A`$ with
   $`\zeta_0>0`$ its value at $`\alpha=0`$ and $`|\arg\varrho_A|\le\operatorname{Arg}_A`$. So the integrand of the chart is
   holomorphic in $`\alpha`$ on the disc, for the principal branch. Its modulus is at most a constant times its
   value at $`|\alpha|`$, by the same factor bounds, so the fibre integral is holomorphic too (dominated
   convergence; the factors $`b''^{1+\eta}\tau^\eta(1-b_3)^{1+\eta}`$ are holomorphic since
   $`\operatorname{Re}(1-b_3)>0`$, the Jacobian is a polynomial, and the chart's cuts are fixed fibre conditions).
2. *Part 1 of Propositions R and R′.* Let $`|\beta|\le R`$ with $`\nu=\rho/\beta\in(0,\nu_1)`$ real (the first
   region), or $`|\rho|\le R\nu_1`$ with $`n=\beta/\rho\in(0,1/\nu_1]`$ real (the second). Let $`u_3`$ be on the lips
   ($`u_3>0`$) or on the keyhole's circle $`|u_3|=r\le\min(r_{\max},\nu/2)`$, and $`\vartheta`$ real. Put
   ```math
   \delta_Q=R\max\Big(1,\frac{T+1}{T(1-R)}\Big)+R\nu_1\Big(\frac{T+R}{T(1-R)}+\frac1T\Big)+\frac cT\sqrt{R\nu_1}.
   ```
   Then $`|{-x_{04}^2/T}-(1+u_3)|\le\delta_Q(1+|u_3|)`$. If $`\delta_Q(1+r_{\max})<1-r_{\max}`$, $`R+r_{\max}<1`$,
   $`r_{\max}<\nu_1`$ and
   $`\operatorname{Arg}_B=\arcsin\!\big(\delta_Q\tfrac{1+r_{\max}}{1-r_{\max}}\big)+\arcsin\max\big(\tfrac R{1-r_{\max}},\tfrac R{\nu_1}\big)<\pi/2`$,
   then no propagator vanishes on the region and on the circle, and $`G=u_3\zeta`$ is its value $`G_0`$ at
   $`\beta=\rho=0`$ times a factor of argument at most $`\operatorname{Arg}_B`$. On the lips $`G_0>0`$, and on the
   circle $`|\arg G_0|\le\pi/6+0.04`$ (for $`r_{\max}\le0.02`$), so $`|\arg G|<\pi`$ and the principal logarithm of $`G`$ is continuous. So
   the angle-averaged integrands of part 1 are holomorphic in the radial coordinate on the discs (at a fixed angle
   only in $`\sqrt\beta`$, resp. $`\sqrt\rho`$; Lemma J, J2), their fibre integrals are holomorphic by the same
   domination as in 1, and the constant $`C`$ in R's proof is explicit.
3. *Consequences.*
   - The zero of $`x_{04}^2`$ in $`u_3`$ lies at $`|u_3|\ge(1-\delta_Q)/(1+\delta_Q)`$: 0.312 at $`T=1.7`$, 0.158 at
     $`T=0.6`$, 0.377 at $`T=4`$. This replaces "$`1-O(R+\sqrt{R\nu_1})`$" in Proposition R′ and in Lemma Q, part 1.
   - The excursion of $`\operatorname{Im}L`$ beyond $`\pm\pi`$ that Proposition R′ part 2 needs is at most
     $`\operatorname{Arg}_B`$, since $`\arg(G_0/u_3)`$ is monotone on R′'s circle when $`r/\nu\le1/4`$: 0.677 at
     $`T=1.7`$, 0.958 at $`T=0.6`$, 0.590 at $`T=4`$. R′ states 0.39, a measured value; the internal review's
     optimisation reaches 0.4005, so 0.39 was not a bound.
   - The bound on $`x_{04}^2`$ holds for every complex $`u_3`$, so it also covers the joins of Lemma A‴ next to
     the near corner (by the review's computation, $`|x_{04}^2/T|\ge0.40`$ there at $`T=1.7`$, 0.19 at $`T=0.6`$).

*Which keyholes.* The circle in 2 is R′'s fixed circle, $`r_0=R_Y/11`$, used where $`\nu\ge\tilde R-r_0`$, so that
$`r_0\le\nu/4`$. Lemma B's circles (radius $`\min(\nu,d_4)/2`$, up to about 0.25 in the first region) are not
covered. They are replaced by R's keyholes at real base points before the outer stage (Proposition P′, item 1).

*Proof.* (1) By the chart's formulas (`twisted_cycle.near_x3_charts`), $`x_{04}^2/\alpha=-(B+D)`$ with
$`B=Tb''+T+1-c\sqrt{\tau b''}\cos\vartheta`$ real and
$`D=-b_3+\tau b_3(1-b_3)-c\sqrt{\tau b''}\,(\sqrt{1-b_3}-1)\cos\vartheta`$. On the region $`b''<1/A_3`$,
$`\tau<A_1/A_3`$ and $`\tau b''<A_1/A_3^2`$ (in the second part $`b''<\tau/A_1`$). With $`s=\sqrt{\tau b''}`$,
$`B\ge(\sqrt{T+1}-\sqrt Ts)^2+Tb''(1-\tau)\ge B_{\min}`$, since $`\tau<1`$ and $`\sqrt Ts<\sqrt{T+1}`$. Next,
$`|b_3|\le e`$, and $`|\sqrt{1-b_3}-1|=|b_3|/|1+\sqrt{1-b_3}|\le e/(1+\sqrt{1-e})`$, because
$`\operatorname{Re}\sqrt w\ge\sqrt{\operatorname{Re}w}`$; so $`|D|\le D_{\max}`$. Then
$`x_{01}^2=-(1-b_3)(1+\alpha(1+\tau b_3))`$, $`x_{02}^2/\alpha=-(1-b_3)(1+\tau b_3)`$ and
$`x_{03}^2/(b''\alpha^2)=(1-\tau)+\tau b_3`$ are bounded below by $`(1-e)(1-R_x(1+ge))`$, $`(1-e)(1-ge)`$ and
$`1-g-ge`$. In $`\zeta=-x_{02}^2x_{04}^2/(x_{01}^2x_{03}^2T)`$ the power $`\alpha^2`$ and the factors $`1-b_3`$ cancel,
leaving $`\zeta_0=B/(b''(1-\tau)T)`$ times four factors, each within the stated distance of 1. (2) With
$`\alpha=(u_3+\rho)/(1-\beta)`$ and $`\kappa=\sqrt\rho\cos\vartheta`$ (which give $`x_{03}^2=u_3`$),
```math
-\frac{x_{04}^2}T-(1+u_3)=-\beta+u_3\frac{\beta(T+1)}{T(1-\beta)}+\rho\frac{1+\beta/T}{1-\beta}+\frac\rho T-\frac cT\sqrt\rho\cos\vartheta ,
```
and in both regions $`|\beta|\le R`$, $`|\rho|\le R\nu_1`$. In the first region
$`x_{02}^2=-\beta(u_3+\nu)/(1-\beta)`$ and $`x_{01}^2=-\beta(u_3+\nu+1-\beta)/(1-\beta)`$, with $`|u_3+\nu|\ge\nu/2`$ on
the circle and $`\ge\tilde R`$ on the lips; in the second $`x_{02}^2=-\rho(nu_3+1)/(1-\beta)`$ and
$`x_{01}^2=-\rho(nu_3+1+n(1-\beta))/(1-\beta)`$, with $`|nu_3+1|\ge1-r_{\max}/\nu_1`$. The factors $`1-\beta`$ cancel
in $`\zeta`$, and the radial powers cancel against the measure as in Proposition R. Either branch of $`\sqrt\rho`$
gives the same bound, and the angle average is even in it. $`\square`$

*The set.* At $`T=1.7`$, $`R_x=0.1`$, $`A_1=1.2`$, $`A_3=2.2`$, $`R=0.05`$, $`\nu_1=0.5`$, $`r_{\max}=0.02`$ (run 45, Arb):
$`B_{\min}-D_{\max}=0.868`$, $`\operatorname{Arg}_A=0.304`$; $`\delta_Q=0.524`$, margin 0.446, $`\operatorname{Arg}_B=0.677`$.
At $`T=0.6`$ and at $`T=4`$ (with $`A_1=1.4`$) every condition also holds (smallest margins 0.239 and 0.335).

*Checks (run 45; criteria fixed before the run, amended before any computation).*
1. The identities, exactly (sympy).
2. The conditions in Arb, as above.
3. Sampling, $`7.7\times10^5`$ points in the $`\alpha`$-chart (not the registered $`10^6`$; recorded) and $`10^6`$ in
   each region of part 1: every bound holds. Sample extremes: $`\min|x_{04}^2/\alpha|=1.32`$ against 0.87;
   $`\max|D|=0.070`$ against 0.120; deviation in part 1 0.42 against 0.52; arguments 0.14 and 0.41 against 0.30 and
   0.68. The internal review's optimisation goes beyond some of these (1.311; 0.438), still within the bounds. The
   check printed no pass line; the bound $`\nu/2`$ on the circle was confirmed post hoc.
4. Controls that must fail do: with $`A_3=1.05A_1`$ and $`R_x=0.6`$, $`|x_{04}^2/\alpha|`$ reaches 0.005; with $`R=0.4`$,
   $`\nu_1=2`$, $`|x_{04}^2/T|/|1+u_3|`$ reaches 0.001. Both lie far outside every condition, so they test the
   detector rather than the sharpness of the conditions. The review found a sharp one: $`g(1+e)<1`$ is attained.
   With $`A_3=A_1/0.95`$, $`R_x=0.064`$ passes and $`R_x=0.07`$ gives a zero of $`x_{03}^2`$.

*Review.* Internal review 45 accepted the lemma with changes, all made: the domination and the branch of $`G`$
stated; "angle-averaged"; which keyholes; the consequences for R′ and Lemma Q; the names $`\delta_Q`$,
$`\varrho_A`$. It re-derived 19 identities from the invariants, recomputed every margin at 200 bits, and found no
violation in $`2\times10^6`$ points per $`T`$ and differential evolution at $`T=0.6,1.7,4`$.

**Lemma A‴ (the joins on the tube boundaries: the chain $`C_{\rm tube}`$
of Proposition P′).** Assume the hypotheses of Proposition P′, and take
the edge piece $`0<\beta<1`$. At a real base point, write $`\alpha_c`$ and
$`r_t`$ for the centre and the radius of a tube in the $`\alpha`$-line:
- *The tube around $`(2,3)`$.* $`\alpha_c=\alpha_2`$, and $`r_t`$ is:
  - $`\tilde R/(1-\beta)`$ next to the near corner ($`\beta<R`$), on R′'s
    tube boundary $`|u_3+\nu|=\tilde R`$;
  - $`R_y`$ in the middle, with $`R_y\ge R_xR_Y`$, which the quarter claim
    of part 2 of R needs ($`R_y=R_bR_Y`$ is admissible for A″);
  - $`bR_Y`$ next to $`x_3`$, with $`b=1-\beta<R_b`$. Take $`R_b\ge R_x`$,
    so that A″'s tube is $`bR_Y`$ on all of $`b<R_x`$.
- *The tube around $`(3,4)`$.* $`\alpha_c=\alpha_4`$ and $`r_t=bR_Y`$, for
  $`b\ge R_x`$. For $`b<R_x`$ the $`c`$-chart of Proposition R writes the
  joins out.

Let $`s=(\alpha_3-\alpha_c)/r_t`$, and let $`r_\alpha`$ be the radius in
the $`\alpha`$-line of the circle of R or R′. With
$`x=(\alpha-\alpha_3)/(\alpha-\alpha_c)`$, A″'s loop $`H`$ (the circle
$`|x-0.3|=0.7`$) is the vertical line
$`\operatorname{Re}\alpha=\alpha_c+(\alpha_3-\alpha_c)/1.4`$. It meets
the tube exactly when $`s<1.4`$.

Assume $`r_\alpha/r_t<1/3`$. This holds with room:
- $`r_0/\tilde R\le1/4`$ next to the near corner (R′);
- $`r_0(1+P)/R_Y\le1/5`$ in the $`b`$-chart, from $`r_0(1+A_1)\le R_Y/5`$;
- at most 0.2 along the edge $`(3,4)`$ for $`b\ge R_x`$;
- far less in the middle, where R's circle is capped.

1. *The joined fibre.* For $`s<1.4`$, let $`F_b`$ be the following fibre,
   oriented like the real $`\alpha`$-line:
   - inside the tube, the chord of $`H`$, run downward (this is $`H`$
     counterclockwise in $`x`$, as in A″);
   - outside the tube, R's keyhole (the lips along $`(\alpha_3,\infty)`$
     and the circle $`|\alpha-\alpha_3|=r_\alpha`$), as far as it lies
     outside;
   - the arcs $`J_b`$ of the tube boundary, run counterclockwise about
     $`\alpha_c`$: from the keyhole's last point outside the tube (upper
     side) to the upper end of the chord, and from the lower end of the
     chord to the keyhole's first point outside (lower side).

   There are three cases:
   - $`s<1-r_\alpha/r_t`$: the lips cross the boundary on the real axis;
   - $`|s-1|\le r_\alpha/r_t`$: R's circle crosses it. Here
     $`r_\alpha/r_t<1/3`$ keeps the ends of the chord outside R's disc;
   - $`s>1+r_\alpha/r_t`$: the keyhole stays outside. The arc runs from one
     end of the chord to the other and closes it into a loop round the cap
     of the tube to the right of $`H`$, which contains no zero.

   For $`s\ge1.4`$, $`F_b`$ is R's keyhole. Within each region of the radii,
   $`F_b`$ depends continuously on the base point, across the cases too.
   Where the radii change ($`\beta=R`$, $`b=R_x`$), the jumps are J1 faces
   over real base hypersurfaces; Proposition P′ lists them. Set
   $`C_{\rm tube}=\bigcup_bJ_b`$, over the base points with $`s<1.4`$, for
   both tubes.
2. *$`F_b`$ is homotopic to Lemma S′'s keyhole $`K_b`$* in the
   $`\alpha`$-line minus the zeros, with the branch continued along the
   path.
   - Both lie in the union of two sets, minus $`\alpha_3`$: the disc
     $`|\alpha-\alpha_3|<D_b`$, with $`D_b`$ the distance to the nearest
     other zero; and a neighbourhood of the closed half-plane to the right
     of $`H`$.
   - That union has $`\pi_1=\mathbb Z`$ and contains no other zero (A″, at
     real base points). The two paths have the same ends and the same
     winding about $`\alpha_3`$. In the second and third cases R's circle
     stays in the half-plane, because $`r_\alpha/r_t<1/3`$.
   - So $`\int_{F_b}=\int_{K_b}`$, and the 2-chains $`E_b`$ of Proposition
     P′ exist with the joins included.
   - Where $`s\ge1.4`$ the step rests on the quarter claim of part 2 of R,
     proved at real base points in Proposition P′'s checks (there the
     ratio is at most 0.18), and at complex ones by Lemma Q.
   - The two keyholes do not, in general, differ by an annulus. Inside the
     tube, R's circle encloses $`\alpha_c`$ when $`s<r_\alpha/r_t`$. It
     crosses $`H`$ when $`r_\alpha>(2/7)s\,r_t`$. $`F_b`$ is unaffected,
     since in the first case it does not use the circle.
3. *$`C_{\rm tube}`$ lies in the complement, where A″'s bounds hold.*
   - *The tube around $`(2,3)`$.* On the joins $`y=r_te^{i\varphi}`$ and
     $`x=1-se^{-i\varphi}`$, with $`\cos\varphi\ge s/1.4`$ (they lie in
     $`H`$'s disc). So $`|x|^2\le1-\tfrac37s^2<1`$.
   - *The tube around $`(3,4)`$.* The same, with $`(Y,x)`$.
   - *Distances.* In all three cases the joins keep a distance of at least
     $`r_\alpha`$ from $`\alpha_3`$ and $`r_t`$ from $`\alpha_c`$. The other
     zeros lie outside the closed unit disc of $`x`$.
   - *Next to the near corner* $`|y|=\tilde R/(1-\beta)`$. So the bounds of
     A″ and T′ are needed on $`|y|\le\tilde R/(1-R)`$. There is room: the
     tube bound is 0.145 at $`\beta=0.05`$ ($`\tilde R=0.02`$, $`T=1.7`$).
   - As $`s\to0`$ the joins tend to $`x=1`$, $`\rho=0`$. That is an end in
     $`\sigma=0`$.
4. *Regularisation.* In the chart of each corner the joins are fixed in
   the fibre coordinates. So $`C_{\rm tube}`$ is $`(0,R)\times C_0`$ in the
   radial coordinate, with $`C_0`$ independent of it.
   - *Near corner* ($`\beta<R`$). In the chart of part 1 of R′, with fibre
     $`(\nu,u_3,\vartheta)`$ and $`\nu=\rho/\beta`$, the following are
     fixed: the boundary $`|u_3+\nu|=\tilde R`$, R′'s circle $`|u_3|=r_0`$,
     the lips, and $`H`$ ($`x=u_3/(u_3+\nu)`$). Here $`s=\nu/\tilde R`$ and
     $`r_\alpha/r_t=r_0/\tilde R`$.
   - *First far corner* ($`b<R_x`$). In the $`b`$-chart of part 2 of R, with
     fibre $`(P,U,\vartheta)`$, the following are fixed: $`|U+P|=R_Y`$,
     R's circle $`|U|=r_0(1+P)`$, the lips, and $`H`$ ($`x=U/(U+P)`$).
     - Here $`s=P/R_Y`$.
     - The $`\lambda`$-chart has no joins: there $`P>A_1`$, so
       $`s>1.4`$.
     - The $`\alpha`$-chart's cut $`\alpha/b\le A_3`$ holds on the joins,
       where $`|\alpha/b|\lesssim R_Y`$.
   - *The tube around $`(3,4)`$, $`b<R_x`$.* The $`c`$-chart writes the
     joins out, the same for every $`b`$. Their face at $`\beta=0`$ is a J1
     face.
   - *The form on $`(0,R)\times C_0`$* is $`(\text{radial})^{\lambda-1}`$
     times a function holomorphic in the radial coordinate on the disc:
     - $`x_{02}^2\propto u_3+\nu`$ (resp. $`U+P`$) has modulus
       $`\tilde R`$ (resp. $`R_Y`$);
     - $`x_{03}^2\propto u_3`$ (resp. $`U`$) is kept from 0 by the circle;
     - $`x_{01}^2`$ and $`x_{04}^2`$ by the bounds of part 1 of R′ and
       part 2 of R.

     So Lemma T2 applies, as for the arcs $`B`$ of Proposition A″: one
     circle at each corner, with J2 side faces. In the middle of the edge
     $`(2,3)`$, and along the edge $`(3,4)`$ for $`b\ge R_x`$, there is no
     circle and no pole.
   - *Next to the near corner* the integrand is holomorphic in $`\beta`$
     only after the transverse average; at a fixed angle it is holomorphic
     in $`\sqrt\beta`$ (Lemma P, item 4). So the chain closes across the
     slit only over the whole range of the angle (Lemma J, the J2 remark).
     In the $`b`$-chart T2 holds at a fixed angle.
   - *For $`-1<p<0`$* (Proposition R, with the lips into the zero) the joins
     are the same without the circle. At $`(s,\varphi)=(1,0)`$ they meet
     $`x_{03}^2=0`$, where the form is $`O(|U|^{-1-\operatorname{Re}p})`$.
     That is integrable on $`C_0`$ in two dimensions, uniformly on the disc,
     so Lemma T2 holds by domination.
   - *The band next to the near corner* lies between A″'s boundary
     $`|y|=R_y`$ and $`|y|=\tilde R/(1-\beta)`$.
     - It is a holomorphic sweep (Proposition P′, item 2) when parametrised
       by $`x\in H`$ with $`|y|`$ rescaled.
     - Taken slice by slice, its end on $`|y|=R_y`$ is not analytic where
       $`H`$ is tangent to that circle.
   - *Weights that are not entire.* Inside the tube, part 3 of A″ must use
     the $`c`$-chart's $`H`$ (the keyhole in $`x`$), which its "lips
     allowed" permits.
   - *An amendment to part 1 of R′.* With the joins on its boundary, R′'s
     circle is needed from $`\nu\ge\tilde R-r_0`$ on, where it first meets
     the outside of the tube, not only from $`\nu\ge\tilde R`$.
5. *Consequence, for the edge piece $`0<\beta<1`$.* $`C_{\rm tube}`$ is the
   chain that Proposition P′ left unwritten.
   - With it, hypotheses (i) and (ii) of Lemma P hold for this edge piece,
     with $`A_1`$ satisfying Lemma M's third condition and
     $`R_y\ge R_xR_Y`$, granted the faces at $`\beta=0`$. Those are kept in
     $`\tilde R`$ as Proposition P′ lists them.
   - The quarter claim of part 2 of R is proved at real base points
     (Proposition P′'s checks) and at complex ones (Lemma Q).
   - The edge piece $`-T<\beta<0`$ is Lemma O below:
     - its near end is at $`x_1`$ and its far end at $`x_4`$;
     - its tubes are around $`(4,1)`$ and $`(3,4)`$;
     - an earlier version of this item put its far corners at $`x_1`$.
   - The tameness of $`\tilde R`$: Proposition W for the solid chains,
     Proposition W′ for its faces, with some rows argued; Corollary D gives
     the tameness of $`K`$ without W′'s table. Still open: the absolute
     integrability of the downstream keyholes.

*Checks* (criteria fixed before each run). At each base point the joined
fibre is integrated in the $`\alpha`$-line: the lips with the branch of
each side, R's circle, the arcs graded towards $`\alpha_3`$, and the
chord. It is compared with the integral over the real $`\alpha`$-line
with $`-i0`$ (`twisted_cycle.slice_integrals`, which uses neither the
tube nor $`H`$). Weights: $`1`$, $`L^2+\pi^2`$, $`z^{0.2}`$. $`T=1.7`$ and
4.
- *The tube around $`(2,3)`$.* $`\beta\in\{0.02,0.1,0.5,0.9,0.98\}`$; $`s`$
  from 0.02 to 1.6, including the zone where R's circle straddles the
  boundary; four angles.
  - 1020 points, covering all three cases (432, 228, 240, and 120 with no
    chord).
  - Largest relative difference $`1.9\times10^{-9}`$ (bound $`10^{-7}`$).
  - On the joins the distance to $`\alpha_3`$ is never below R's circle,
    and the other zeros are at least $`12r_t`$ away.
- *The tube around $`(3,4)`$.* $`\beta\in\{0.5,0.8,0.9\}`$, with base points
  next to the edge (at fixed $`\beta`$ the edge is the single point
  $`\rho_*=b^2T/(T+1)`$, $`\vartheta=0`$ of the slice).
  - 1080 points, largest difference $`8.2\times10^{-10}`$.
  - The other zeros are at least $`34r_t`$ away.
  - Here the loop of `slice_integrals` (A″'s $`H`$ for the tube around
    $`(2,3)`$) differs from the real line by up to 1.05, as it should: it
    encloses $`\alpha_4`$, where part 1 of A″ does not apply.
- *Controls, which must fail.*
  - Leaving out the arcs fails at 0.986 and 0.988 of the points with arcs.
  - Exchanging the branches of the two lips must fail too (see the record).
- *In the repository* (`twisted_cycle.tube_join` and `tube_join_survey`,
  with a test; criteria fixed in the test). 96 rows: $`T=1.7`$ and 4,
  $`\beta\in\{0.1,0.5,0.9\}`$, $`s\in\{0.3,1,1.2,1.6\}`$, two angles, the
  weights $`z^{0.2}`$ and $`L^2+\pi^2`$. All four cases occur; the largest
  difference is $`1.7\times10^{-10}`$ (bound $`10^{-7}`$); both controls
  change the value by at least 0.011 at every row.
- *Scope of these runs.* They test items 1 to 3 at A″'s radius $`R_y`$,
  with R's circle capped ($`r_\alpha/r_t\approx0.002`$ next to the near
  corner). They do not test the radii of item 4. The bound
  $`|x|\le0.999911`$ they report is the analytic bound at $`s=0.02`$.
- *Internal review, at the radii of item 4* (its own implementation, 35
  digits). Base points: the near corner at $`\beta=0.005`$, on
  $`|u_3+\nu|=\tilde R`$ with $`r_0/\tilde R=1/4`$ (the largest R′ allows);
  and the first far corner at $`b=0.005`$, in the $`b`$-chart. Weights
  $`z^{0.3+0.4i}`$ and $`L^2+\pi^2`$; 32 base points.
  - $`F_b`$ against Lemma S′'s keyhole: $`6.7\times10^{-36}`$. That keyhole
    against a turned real line: $`2.6\times10^{-36}`$.
  - On every arc sample, $`|x|^2\le1-\tfrac37s^2`$ and the distance to
    $`\alpha_3`$ is at least $`r_\alpha`$.
  - The joins are fixed in $`(\nu,u_3)`$ and in $`(P,U)`$ to
    $`3\times10^{-35}`$ across three radial values. With the circle fixed in
    $`\alpha`$ instead, the junction moves by $`2\times10^{-4}`$.
  - Running the arcs clockwise fails at all 64 points (the control).
  - At 4 of the 32 points R's circle encloses $`\alpha_2`$, and at 8 it
    crosses $`H`$. These are the cases that defeat an annulus argument.
- *Lemma T2 on $`C_0`$* (the same review; $`\eta=0.3`$, $`T=1.7`$,
  $`z^{0.3+0.4i}`$).
  - Near corner, with the angle averaged: the segment equals the circle
    over $`e^{2\pi i\eta}-1`$ to $`4\times10^{-16}`$.
  - At a fixed angle it misses by $`1.4\times10^{-2}`$. This is the
    control: there the integrand is holomorphic in $`\sqrt\beta`$ only.
  - $`b`$-chart, at a fixed angle: $`6\times10^{-12}`$, with
    $`e^{4\pi i\eta}`$.

*Record.*
- *The first run failed its control.* Exchanging the branches of the lips
  changed the result at only 0.663 of the points, against 0.9 required. The
  weight 1 is single-valued, so the exchange cannot change it, and it is a
  third of the points. The rerun restricted the control to the branched
  weights, with the criterion fixed before it, and gave 0.994 and 1.000.
  Everything else passed in both runs.
- *What the internal review found in the draft:*
  - item 2 argued from an annulus between the two keyholes, which is false
    inside the tube;
  - the constant of the bound on $`|x|`$ was 0.43, not $`3/7`$;
  - the condition on $`r_\alpha/r_t`$ was missing;
  - continuity was claimed across the changes of radius;
  - item 4 applied Lemma T2 at a fixed angle next to the near corner;
  - the consequence was stated for both edge pieces and without the
    quarter claim.

  Its first version of item 4 also put the joins next to the near corner on
  A″'s $`R_y`$, with R's circle fixed in $`\alpha`$. That is not fixed in
  the fibre coordinates.

  The statement above is the corrected one.

**Lemma O (the other edge piece, by relabelling).** Let both diagonals
be spacelike. Relabel the square backwards,
$`(x_1,x_2,x_3,x_4)\to(y_1,y_2,y_3,y_4)=(x_2,x_1,x_4,x_3)`$
(CUSP_LOCAL_MODEL section 11.3), and measure lengths in units $`s'=-1`$.
This changes the names and the unit of length, by a factor $`1/\sqrt T`$;
it is not a Lorentz map.
- *The invariants and the weight.*
  - $`s'=t`$ and $`t'=s`$ before the rescaling, so $`T'=1/T`$.
  - $`y_{0i}^2=x_{0\sigma(i)}^2/T`$, with $`\sigma`$ the relabelling.
  - $`z'=1/z`$, and the branch of $`L`$ on the real chain (the sum of the
    principal logarithms of the $`-i0`$ invariants) goes to $`L'=-L`$.
- *The coordinates.*
  - $`p_1'=-p_1/\sqrt T`$, so the foliation by the null hyperplanes
    orthogonal to $`p_1`$ is the same, with $`\beta'=-\beta/T`$; the range
    $`-T<\beta<0`$ is $`0<\beta'<1`$.
  - On each leaf the lines along $`p_1`$ are the same lines:
    $`\alpha'=\gamma-\alpha`$, with $`\gamma`$ and the transverse data
    $`(\rho',\kappa')`$ affine in $`(\rho,\kappa)`$ at fixed $`\beta`$;
    $`\kappa'=(\kappa+\beta\sqrt{(1+T)/T})/\sqrt T`$.
  - The orientations of the fibre ($`\alpha`$) and of the base
    ($`\beta`$) both reverse. The Jacobian of
    $`(\alpha,\beta,\kappa,\nu)\to(\alpha',\beta',\kappa',\nu')`$ is
    $`+T^{-2}`$, so $`d^4x_0`$ and the orientation of the real chain are
    kept.
- *The two factors.*
  - At corresponding base points the $`\alpha`$-line integral of
    $`t\,f(L)/\prod x_{0i}^2`$ is $`T^{-2}`$ times that of
    $`t'f(-L')/\prod y_{0i}^2`$ (with $`t=-T`$, $`t'=-1/T`$).
  - With the measures of each labelling ($`d\beta=T\,d\beta'`$,
    $`d^{2+2\eta}y=T^{1+\eta}d^{2+2\eta}y'`$), the piece itself is
    $`T^{\eta}`$ times the relabelled piece. This is the term
    $`T^{\eta}A(-p;1/T)`$ of CUSP_LOCAL_MODEL section 11.3.

So the edge piece $`-T<\beta<0`$ with the weight $`f`$ is $`T^\eta`$ times
the edge piece $`0<\beta'<1`$ of the relabelled square with the weight
$`f(-\,\cdot)`$. Its keyhole is around the zero of $`x_{04}^2`$, which is
$`T\,y_{03}^2`$.

*Consequence.* The statements of the first piece hold for the relabelled
square at $`T'`$, with $`f(-\,\cdot)`$ and the radii chosen at $`T'`$:
Theorem T; Propositions T′, T″, A″, R and R′ with Lemma M; Proposition
P′; Lemma A‴ with the quarter claim.
- *The ranges of $`p`$ are not invariant.* For $`z^p`$ on the second
  piece, R covers $`0<p<1`$ and R′ part 1 covers
  $`-(1-\eta)<\operatorname{Re}p<1`$. Both pieces are covered for
  $`|\operatorname{Re}p|<1-\eta`$.
- *Strips.* The strips used for the full integrand ($`2\pi+\delta`$,
  $`\pi+\delta_1`$, Theorem T's) are symmetric under $`L\to-L`$; $`N`$ must
  be taken symmetric, as the one used here is. The asymmetric strip and
  growth condition of CUSP_LOCAL_MODEL section 8, which Theorem T cites
  for the model, are not symmetric. That does no harm, since the model is
  applied at $`T'`$ with $`f(-\,\cdot)`$. $`\delta_1`$ and the radii are
  those at $`T'`$.
- *Normalisation.* $`c_c`$ and the sign relative to example 36 are
  unchanged: the form $`w`$ is invariant and the Jacobian positive. Every
  period of this piece carries $`T^\eta`$. That leaves the leading terms
  unchanged and moves the single pole by $`j_{-2}\log T`$.

Hence hypotheses (i) and (ii) of Lemma P hold for this edge piece on the
same terms as for $`0<\beta<1`$.

*Where the piece sits.*
- $`\beta'\to0`$ sends $`x_{01}^2\to0`$, so the near end is at
  $`y_2=x_1`$, next to the prolongation of $`(y_1,y_2)=(1,2)`$.
- The far end is at $`y_3=x_4`$ ($`\beta=-T`$). Corner 1 is next to the
  edge $`(y_2,y_3)=(4,1)`$ and corner 2 next to $`(y_3,y_4)=(3,4)`$.
- With the first piece (near end $`x_2`$, far end $`x_3`$) every cusp is
  met once, with the weights $`1`$ at a near end and
  $`\tfrac12,\tfrac12`$ at a far end. That is 2 units per piece, so
  $`4M[F]/\eta^2`$ in all.
- The image of the first piece under the relabelling $`i\to i+2`$, used for
  the far-end lifted periods above and in the internal review's
  four-dimensional sign check, is an edge piece of the foliation
  orthogonal to $`x_4-x_3`$. It is not this piece. The lifts that the
  decomposition along $`p_1`$ needs (near end at $`x_1`$, far end at
  $`x_4`$) come from this lemma, at $`T'=1/T`$.

*The parameter range.* The content is in the range of $`T`$, not in the
algebra. Large $`T`$ is small $`T'`$, where the radii must shrink:
- $`|\operatorname{Re}L|`$ grows like $`2\sqrt{2R_Y(1+T')/T'}`$ at the
  far end;
- Lemma M's fourth condition $`k'-\sqrt{c_1}>\sqrt{c_1/2+R_Y}`$, with
  $`k'=1/\sqrt{T+1}`$, needs $`R_Y`$ of order $`k'^2`$.

No statement of the first piece fixes $`T`$, so this is a choice of
constants, not a new condition. The quarter claim's proof uses Lemma M's
first and third conditions, and $`c_1<1`$ from its fourth. It holds for
every $`T>0`$. Its internal review's check ran from $`T=0.3`$ to 100,
which covers both pieces for $`0.3\le T\le3.3`$.

*Checks* (criteria fixed before each run).
- *Slice by slice.* The direct side computes the real $`\alpha`$-line of
  the piece $`-T<\beta<0`$ from the $`-i0`$ of each invariant (mpmath,
  independent of the repository's code). It is compared with
  `slice_integrals` at the relabelled point with $`f(-\,\cdot)`$, times
  $`T^{-2}`$.
  - Grid: 81 base points ($`T\in\{0.5,1.7,4\}`$,
    $`\beta/T\in\{-0.1,-0.5,-0.9\}`$, three $`\rho`$, three angles) and
    four weights ($`z^{0.2}`$, $`z^{-0.35}`$, $`z^{0.25+0.3i}`$,
    $`L^2+\pi^2`$).
  - Every base point maps to an admissible one, with $`x_{04}^2`$'s zero
    leftmost, as the relabelling predicts.
  - The two sides agree to $`2.1\times10^{-11}`$.
  - The meaningful control: $`f`$ in place of $`f(-\,\cdot)`$ misses by at
    least 0.068. The second control is weak: with $`x_{04}^2`$'s zero
    displaced like the others, the contour closes and gives 0 for any
    integrand.
  - *A criterion that failed.* The run also required A″'s loop $`H`$ at
    the relabelled point to match, to $`10^{-7}`$. It missed by up to 3.8
    at 4 of the 81 points.
    - That criterion tests A″, not this lemma: it is the first criterion
      plus A″'s loop against `slice_integrals`' own real line.
    - Only 8 of the 81 relabelled points lie inside A″'s tube range. $`H`$
      also works at 69 points outside it.
    - At 3 of the failures the zero of $`y_{04}^2`$ lies inside $`H`$'s
      disc. At the fourth (a miss of $`2\times10^{-4}`$) it lies just
      outside.
    - So the criterion was set wrongly. It is recorded as failed.
    - Post hoc, at the 77 points selected after the run (those where $`H`$
      meets `slice_integrals`' own line), the loop matches to
      $`2.7\times10^{-9}`$.
  - `twisted_cycle.other_piece_slice` repeats the comparison in double
    precision, and the tests run it.
- *Internal review's check.* The review used its own code on both sides
  (an indented real axis, logarithms continued from $`-i0`$), with its
  criteria fixed first.
  - Kinematics and weights: $`T\in\{0.2,10\}`$, 72 points, and the
    weights $`z^{0.4}`$, $`z^{-0.6+0.5i}`$, $`L^2+\pi^2`$ and
    $`1/(L-7i)`$.
  - Agreement: $`2.6\times10^{-15}`$ between its own two sides, and
    $`1.2\times10^{-10}`$ against `slice_integrals`.
  - Controls: $`f`$ in place of $`f(-\,\cdot)`$ misses by at least 0.108,
    and flipping the sign of the shift in $`\kappa'`$ misses at all 72
    points.
  - In four dimensions, under a random Lorentz boost, at 30 points for
    each of $`T=0.2,1,10`$:
    - the coordinates map to $`2\times10^{-14}`$;
    - $`L'=-L`$ holds to $`6\times10^{-13}`$;
    - the integrand identity holds to $`8\times10^{-13}`$;
    - the Jacobian is $`+T^{-2}`$.
- *Joins* (Lemma A‴): `tube_join_survey` at $`T'=1/1.7`$ and $`1/4`$, with
  $`z'^{-0.2}`$ (that is, $`z^{0.2}`$) and $`L^2+\pi^2`$.
  - 96 rows, all four cases, largest error $`1.7\times10^{-10}`$.
  - Controls: without the arcs the miss is at least $`7.5\times10^{-4}`$;
    with the lips exchanged, at least $`1.2\times10^{-2}`$.
  - This covers the tube around $`(4,1)`$ only. The tube around $`(3,4)`$
    at $`T'`$ was not rerun.
- *Not checked at $`T'`$:* the other chain-level statements. They are
  inherited from the first piece at $`T'=1/T`$, which were checked at the
  shapes listed with them.
- *Record.*
  - The first two runs of the slice check failed through errors in its
    direct side. The first subtracted a half-line, and used the factor
    $`T^{-3}`$, derived with $`t'=-1`$ where these units give
    $`t'=-1/T`$. The second used the principal logarithms of the
    invariants on a line that crosses their cuts.
  - In the second run $`F=1`$ agreed to six digits at every point, which
    located the error in $`L`$.
  - The third run corrected both, with the tolerances and controls
    unchanged.
  - The internal review found these errors in the draft:
    - the draft omitted the change of unit;
    - it called the piece $`T^{-2}`$ times the relabelled one, where
      that factor holds for the $`\alpha`$-line integrals only and the
      piece carries $`T^\eta`$;
    - it called the range of $`p`$ invariant;
    - it said the quarter claim uses Lemma M's first and third conditions
      only.

**Lemma W (when the integral over a chain is its regularised period).**
Let $`D_j`$ be the boundary divisors of Lemma C's compactification
$`\bar X`$, with local equations $`f_j`$ and exponents $`\lambda_j`$ (the
order of the form plus 1). Work on the smooth double cover in the
orbifold charts. Let $`C`$ be an absolutely integrable, locally finite
5-cycle in $`X`$ with coefficients in the local system, made of finitely
many pieces that are subanalytic in $`\bar X`$. Assume
$`e^{2\pi i\lambda_j}\ne1`$ for the divisors that $`\bar C`$ meets.

Near each boundary point choose commuting circle actions, one for each
$`j`$, that preserve every $`|f_k|`$ and whose orbits are meridians of
$`D_j`$. The standard choice is $`f_j\mapsto e^{i\theta}f_j`$ with the
other coordinates fixed. For small $`\varepsilon`$ put
$`C_\varepsilon=C\cap\{|f_j|\ge\varepsilon\ \forall j\}`$ and
$`\Gamma^J_\varepsilon=C\cap\{|f_j|=\varepsilon,\ j\in J;\ |f_k|\ge\varepsilon,\ k\notin J\}`$,
and

```math
\operatorname{reg}_\varepsilon C=C_\varepsilon+\sum_{J\ne\emptyset}\Big(\prod_{j\in J}c_{\lambda_j}\Big)\,T^J\ltimes\Gamma^J_\varepsilon ,
\qquad c_\lambda=(e^{2\pi i\lambda}-1)^{-1},
```

with $`T^J\ltimes\Gamma^J_\varepsilon`$ the sweep of $`\Gamma^J_\varepsilon`$
by the actions of $`J`$.
- This is a compact twisted cycle. Since $`c_\lambda(e^{2\pi i\lambda}-1)=1`$,
  the boundary of each sweep cancels the cut $`\partial C_\varepsilon`$
  on $`\{|f_j|=\varepsilon\}`$, inductively in $`|J|`$.
- $`C-\operatorname{reg}_\varepsilon C`$ is a locally finite cycle in the
  punctured $`\varepsilon`$-tubes. Its locally finite homology vanishes
  there by non-resonance: Künneth on the punctured polydiscs, then
  Mayer–Vietoris over the strata. So it is a locally finite boundary, and
  $`\operatorname{reg}_\varepsilon C`$ represents $`\operatorname{reg}C`$
  (Aomoto and Kita, §3.2, for the construction).

Then:
1. *The torus terms.* Write $`\Omega=\prod_{j\in J}f_j^{\lambda_j-1}H\,df_J\wedge dg`$
   in the coordinates $`(f_J,g)`$. For real $`\lambda_j`$,

   ```math
   \Big|\int_{T^J\ltimes\Gamma^J_\varepsilon}\Omega\Big|\le(2\pi)^{|J|}\,\varepsilon^{\sum_J\lambda_j}\,V_J(\varepsilon),
   \qquad V_J(\varepsilon)=\sup_\theta\int_{\Gamma^J_\varepsilon}|H\circ\mathrm{rot}_\theta|\,|dg|_\Gamma| .
   ```

   - If $`\Gamma^J_\varepsilon`$ is a union of orbits of the action of some
     $`j\in J`$, the sweep is degenerate and the term is 0.
   - For a real chain on which $`f_j`$ is real and constant along
     $`\Gamma^{\{j\}}_\varepsilon`$, the bound is asymptotic to
     $`2\pi\varepsilon`$ times the density of $`|\Omega|`$ per unit $`f_j`$
     on that slice.
2. *The criterion.* If every torus term tends to 0 as $`\varepsilon\to0`$,
   then $`\langle\operatorname{reg}C,\Omega\rangle=\int_C\Omega`$, that is,
   $`C`$ is tame.

*Proof.*
1. Integrate over the orbits first. Each orbit gives
   $`\int_0^{2\pi}(\varepsilon e^{i\theta})^{\lambda_j}\,i(\dots)\,d\theta`$.
   The actions fix every $`|f_k|`$. In the degenerate case the swept chain
   has rank at most 4. In the real case $`df_j=0`$ on the slice.
2. The period of $`\operatorname{reg}_\varepsilon C`$ does not depend on
   $`\varepsilon`$. Also $`\int_{C_\varepsilon}\Omega\to\int_C\Omega`$ by
   absolute integrability. $`\blacksquare`$

**Proposition W (the ends of $`\tilde R`$ outside the tubes).** Let both
diagonals be spacelike, $`0<\eta<\tfrac12`$ and $`-1<p<0`$. Take the edge
piece $`0<\beta<1`$, and the solid chains of $`\tilde R`$ outside the
tubes, lifted by Lemma P:
- the Lemma T2 circle chains of parts 1 and 2 of R;
- part 3's lips and capped circles.

Write $`x_0=\alpha p_1+\beta p_2+\kappa e+\nu n`$ ($`x_2=0`$, $`s=-1`$),
with the segment $`\nu=\sqrt\sigma t`$, $`\mu=\sigma(1-t^2)`$ and
$`\kappa^2+\sigma=\rho`$. Put $`b=1-\beta`$, $`u_3=x_{03}^2-\mu=b\alpha-\rho`$
and $`B=-(x_0^2-\mu)/\alpha=\beta+\rho/\alpha=1-u_3/\alpha`$.

1. *Where the ends lie* (the three ends Lemma P names).
   - *At infinity: on the generator
     $`C_\infty=\{P_B=(0:-B:p_1:0)\}`$ of $`T_\infty`$, never at $`I`$.*
     - Every circle of $`\tilde R`$ has bounded radius $`r`$:
       - $`r_0`$ on part 1's region (R′);
       - $`r_0(b^2+\tilde\rho)\le r_0(1+A_1)R_x^2`$ in part 2's charts;
       - $`\min(r_0(b^2+\tilde\rho),R_x^2R_Y/5)`$ on part 3 (R's cap).

       So $`B\in[\beta,1]`$ on the lips, and $`|B-1|=r/|\alpha|`$ on the
       circles.
     - The capped circles at $`\rho\to\infty`$ go to $`P_1`$. Part 1's
       chains have $`|B|\le R+o(1)`$.
     - Cones vanish at $`P_B`$ only for $`B=0`$ ($`T_1,T_2`$:
       $`P_0=[\mathbf X_2-\mathbf X_1]`$), $`B=1`$ ($`T_3`$: $`P_1`$, the
       point at infinity of $`L_3`$) and $`B=-T`$ ($`T_4`$).
     - The cap is needed. R's uncapped circle $`r_0\rho/\beta`$ encloses
       $`\alpha=0`$ once $`\beta\lesssim r_0`$. At large $`\rho`$ it then
       reaches $`I`$, and also $`B=-T`$, that is $`T_4`$ at infinity with
       the negative exponent $`p`$. This happens at $`\varphi=\pi`$,
       $`\beta^*=r_0T/(T+1-r_0)`$.
   - *Along the cone of $`x_3`$: on $`L_3=\{b=\rho=0\}`$* (complex $`\alpha`$
     included). This is reached by part 3's lips and circles, and by part
     2's complex chains ($`b''\to0`$ in the $`\alpha`$-chart, $`q\to0`$ in the
     $`\lambda`$-chart). There only $`T_3`$ and $`Y`$ vanish. $`\bar X`$ has
     normal crossings: away from $`x_3`$, $`dT_3=\alpha\,db`$ and $`dY=dm`$.
     It also has them at $`P_1`$, which is not one of Lemma C's special
     points. Lemma N's blow-up of $`L_3`$ serves the zeros of the slice
     contour; the regularisation needs none.
   - *At $`\rho\to0`$* with $`\alpha`$ bounded below, on real chains and on
     part 2's complex ones ($`P\to0`$, $`\tau\to0`$): only $`Y`$ vanishes.
2. *Exponents and avoidance.* The divisors met are listed below, all with
   $`\lambda>0`$:

   | Divisor | $`\lambda`$ |
   | --- | --- |
   | $`Y`$ | $`2\eta`$ |
   | $`T_\infty`$ | $`1-2\eta`$ |
   | $`T_3`$ | $`-p`$ |
   | Lemma C's divisor $`E_{12}`$ over the edge line $`L_{12}`$, at $`P_0`$ | $`2\eta`$ |

   $`I`$ and the strict transforms of $`T_2`$ and $`T_4`$ (exponent
   $`p<0`$) are not met. $`T_1`$ is not met either.
   - *At $`P_0`$.* The local coordinates are
     $`(w,B,c,d,u)=(1/\alpha,\ B,\ \kappa/\alpha,\ \nu/\alpha,\ m/\alpha)`$,
     with $`wB=\beta/\alpha+c^2+d^2+u^2`$. Then $`T_2=B/2`$,
     $`T_1=(B(1+w)-c^2-d^2-u^2)/2`$ and $`T_4\to T/2`$.
     - This is the normal form of `boundary_resolution.sing` (3), with
       the labels 1 and 2 exchanged: $`X_m=-B`$, $`X_p=-w`$,
       $`(c,d,u)\to i(c,d,u)`$.
     - In the chart $`B=N^2`$ the strict transforms are
       $`T_2'=\tfrac12`$ and $`T_1'=\tfrac12(1+w-v\cdot v)`$, with
       $`v=(c,d,u)/N`$.
     - On the chains,
       $`(|c|^2+|d|^2+|u|^2)/|B|=|\rho|/(|\alpha||\alpha\beta+\rho|)`$.
       This is at most $`1/|\alpha|`$ on real chains, and at most
       $`1/(|\alpha||n\alpha+1|)`$ on part 1's $`\rho`$-circle.
     - So the chains reach $`E_{12}`$ at $`v=0`$, the $`\tfrac12(1,1,1,1)`$
       curve of Lemma C. On the double cover the order along $`N=0`$ is
       $`2\eta-1`$.
   - *$`T_4`$ at finite points.* Outside the tube around $`(3,4)`$, R's
     bracket is bounded below. At complex base points this is Lemma Q
     (part 2) and R's bound for $`|\beta|\le R`$ (part 1).
3. *The torus terms tend to 0.* The actions are named in the table.
   - $`a`$: $`w\mapsto e^{i\theta}w`$ at fixed $`(B,c,d,u)`$.
   - $`b`$: $`m\mapsto e^{i\theta}m`$.
   - $`c`$: $`u_3\mapsto e^{i\theta}u_3`$ at fixed $`(\alpha,\kappa,\nu,m)`$.
   - $`d`$: $`f_3=1-B\mapsto e^{i\theta}f_3`$ at fixed $`(w,c,d,u)`$.
   - $`b`$ does not preserve $`|u_3|`$ along $`L_3`$ or $`|B|`$ at $`P_0`$,
     and does not commute with $`c`$ or $`a`$. "Proposition W's actions,
     corrected" (after this proposition's record) replaces it with
     $`\tilde b`$, which fixes $`B`$. The orders below are unchanged.

   | End | $`J`$ | Action | Torus term |
   | --- | --- | --- | --- |
   | $`T_\infty`$, real lips | $`\{\infty\}`$ | $`a`$ | $`\le2\pi\alpha D(\alpha)=O(\alpha^{-2+\eta})`$ |
   | $`T_\infty`$, capped circles and part 1's chains | $`\{\infty\}`$ | | empty: $`|f_3|\lesssim r|w|<\varepsilon`$, resp. $`|u|=m|w|<\varepsilon`$ |
   | $`Y`$, anywhere | $`J\ni Y`$ | $`b`$ | the $`J\setminus Y`$ bound times $`\tfrac{2}{B(1/2,\eta)}(\varepsilon^2/\sigma)^\eta(1-\varepsilon^2/\sigma)^{-1/2}`$; $`\to0`$ by dominated convergence after splitting off $`\sigma<2\varepsilon^2`$ |
   | $`T_3`$ on $`L_3`$, lips (real and part 2's complex chains) | $`\{3\}`$ | $`c`$ | $`O(\varepsilon^{1+\eta-p})`$ |
   | $`T_3`$ on $`L_3`$, keyhole circles | $`\{3\}`$ | $`c`$ | $`O(\varepsilon^{2+\eta-p})`$, argued |
   | $`T_3`$ at $`P_1`$, lips | $`\{3\}`$ | $`d`$ | $`O(\varepsilon^{1+\eta-p}+r_{\rm cap}^{\eta-2}\varepsilon^{2-\eta-p})`$ |
   | $`T_3`$ at $`P_1`$, capped circles | $`\{3\}`$ | $`d`$ | $`O(\varepsilon^{3-\eta-p})`$, argued |
   | $`T_\infty`$ and $`T_3`$ at $`P_1`$, lips | $`\{\infty,3\}`$ | $`a,d`$ | $`O(\varepsilon^{2-\eta-p})`$ |
   | $`E_{12}`$ at $`P_0`$ | $`\{E\},\{E,\infty\},\{E,Y\}`$ | | empty for $`\varepsilon<R\nu_1`$ |

   Here $`D(\alpha)`$ is the integral of $`|\Omega|/|d\alpha|`$ over the
   slice at $`\alpha`$. The derivations:
   - *$`T_\infty`$.* With $`\rho=\alpha(B-\beta)`$,
     $`\prod|x_{0i}^2-\mu|\asymp\alpha^4B^2(1-B)(B+T)`$ and
     $`|z^p|\asymp(1-B)^{-p}`$. So
     $`D(\alpha)\asymp\alpha^{-3+\eta}\iint(B-\beta)^\eta B^{-2}(1-B)^{-1-p}dB\,d\beta`$,
     finite for $`-1<p<0`$.
   - *$`L_3`$.* The slice $`u_3=\varepsilon`$ needs
     $`r\le\varepsilon`$ and $`\alpha\ge R_x`$, so $`b\lesssim\varepsilon`$
     and $`\rho\le\varepsilon/r_0`$. On the circles, the circle direction
     enters only through its $`\alpha`$-component $`r/b=O(1)`$.
   - *$`P_1`$, lips.* The lips reach $`u_3/\alpha=\varepsilon`$ only where
     $`\varepsilon\alpha\ge r`$.
   - *$`P_1`$, capped circles.* On the slice $`|w|=\varepsilon/r_{\rm cap}`$,
     $`\arg w`$ ranges over $`O(\varepsilon)`$, and the transverse
     coordinates are $`O(\sqrt\varepsilon)`$.
   - *$`P_0`$.* On $`\tilde R`$ near $`P_0`$, $`|B|\ge R\nu_1|w|`$. So
     the $`T_\infty`$ cut comes first.
   - The weakest bound is $`\varepsilon^{-p}`$, at $`P_1`$; it tends to 0
     for $`-1<p<0`$.

*Proof.*
- Part 1 is algebra on the lift: $`B=1-u_3/\alpha`$, and the radii above.
- Part 2 is Lemma C's table, plus the chart computation at $`P_0`$, which
  is exact (sympy). $`T_1`$ and $`T_3`$ would be harmless, with
  $`\lambda=-p>0`$.
- Part 3 is the power counting summarised above. The rows marked
  "argued" are estimates, not checked numerically. $`\blacksquare`$

**Corollary (tameness of $`K`$, first edge piece).** Assume:
- Lemma P's hypotheses (i) and (ii), given by Proposition P′, Lemma A‴ and
  Lemma O;
- that the torus terms of $`\tilde R`$'s faces, of Lemma A‴'s
  $`C_{\rm tube}`$ and of $`F_0`$ (with the faces at $`\beta=0`$) tend to 0.
  Proposition W′ (after this corollary's record) gives this, with six
  rows argued rather than checked. Corollary D, after Proposition F,
  gives $`\langle\operatorname{reg}(K+F_0),\Omega\rangle=\int_K\Omega`$
  on Lemma S′'s range without this assumption.

Then, for $`-1<p<0`$,
$`\langle\operatorname{reg}K,\Omega\rangle=\sum_cP(\tilde A_c)+\int_{\tilde R}\Omega=\int_{K'}\Omega`$.
Here $`\operatorname{reg}K`$ stands for $`\operatorname{reg}(K+F_0)`$, since
$`\partial K=-\partial F_0`$; $`F_0`$ adds nothing (Proposition W′, part 3).
- $`K'`$ is the keyhole chain built with R's and R′'s keyholes, whose
  integral the reduced identities give.
- The $`\tilde A_c`$ meet the boundary only in $`\{\mu=0\}`$, and are tame
  by the $`Y`$ row.

The identity continues in $`p`$:
- $`K`$ does not depend on $`p`$.
- The left side is holomorphic for $`p\notin\mathbb Z`$, by Proposition
  RB, property 4, with $`M_s=z^s`$. Here $`z`$ is a constant times
  $`X_2X_4/(X_1X_3)`$, whose divisor lies in the boundary. Along the
  divisors that $`\bar K_1`$ meets only $`T_3`$'s exponent moves
  ($`\lambda(T_3)=-p`$), and $`\operatorname{reg}F_0=0`$ for every $`p`$
  (property 3). The class is Lemma W's where both are defined (property
  2 and Lemma C). An earlier version argued this through Lemma W's
  explicit chain, whose factors $`c_\lambda`$ depend on $`p`$.
- $`\int_{K'}\Omega`$ is holomorphic on $`-1<\operatorname{Re}p<1-\eta`$,
  by R and R′.

So the identity holds there, $`p\ne0`$. It equals $`\int_K\Omega`$ where
Lemma S′ applies, that is for $`|\operatorname{Re}p|<\min(\eta,\tfrac12-\eta)`$
with Proposition H's weights. Lemma O gives the second piece on
$`-(1-\eta)<\operatorname{Re}p<1`$, with $`T_4`$ in place of $`T_3`$.

*What it settles.* For $`-1<p<0`$, the solid chains of $`\tilde R`$ outside
the tubes meet $`\bar X`$'s boundary only in:
- $`T_\infty`$, on $`C_\infty`$ between $`P_0`$ and $`P_1`$;
- $`T_3`$, along $`L_3`$ and at $`P_1`$;
- $`Y`$;
- $`E_{12}`$ at $`P_0`$, at $`v=0`$.

All have $`\lambda>0`$. They do not meet $`I`$ or the strict transforms of
$`T_2`$ and $`T_4`$, and every torus term tends to 0. So these pieces are
tame by Lemma W, which is proved here up to Aomoto and Kita's construction
of the regularising cycle.

*What it does not settle.*
- The faces of $`\tilde R`$, Lemma A‴'s $`C_{\rm tube}`$, $`F_0`$ and the
  faces at $`\beta=0`$ are treated in Proposition W′. Six rows of it are
  argued rather than checked. Corollary D does not use them.
- Lemma P's hypotheses at complex base points beyond Lemma Q. In Lemma M's chart next to $`(3,4)`$ they are
  Lemma Q′ (run 43). In the $`\alpha`$-chart and in part 1 of R and R′ they are Lemma Q″
  (run 45).
- The identity with $`\int_K\Omega`$ beyond Lemma S′'s range. On
  $`-1<\operatorname{Re}p<1-\eta`$, what continues is
  $`\langle\operatorname{reg}K,\Omega\rangle=\int_{K'}\Omega`$.
- Weights other than $`z^p`$: Proposition F, for the weights of
  GATE_6_BOUNDS Lemma 3 with a strip wider than $`2\pi+4e`$ plus
  Proposition H's margin (the benchmark weights and the three-loop
  weight). It gives an identity of periods over the same chains,
  superposed from the identities for powers on two lines. There is no
  class identity for them as such.

*Checks* (criteria fixed before each run; the square at $`T=1.7`$ in
explicit Minkowski vectors; 80 digits; orders as slopes of $`\log|f|`$
between $`\tau=10^{-6}`$ and $`10^{-8}`$, tolerance 0.05).
- *Run 4 passed.*
  - *Ends.* Thirteen families matched every predicted order:
    - at infinity: real lips at fixed and at growing $`\rho`$; part 1's
      $`\beta`$-circle chain; the capped circle at $`\rho\to\infty`$, which
      reaches $`P_1`$ with $`B=1`$;
    - $`P_0`$, on lips and on part 1's $`\rho`$-circle;
    - $`P_1`$, on lips and on circles;
    - $`L_3`$, at $`\rho\propto b`$, at $`\rho\propto b^2`$, and on the
      $`\alpha`$-chart's complex circle;
    - $`\rho\to0`$, on real and complex base points.

    Only at $`P_0`$ did $`T_1`$ and $`T_2`$ vanish. $`T_4`$ vanished in no
    family.
  - *At $`P_0`$.*
    - $`(|c|^2+|d|^2+|u|^2)/|B|`$ fell from $`4\times10^{-19}`$ to
      $`4\times10^{-25}`$ on the real chain, and from $`5\times10^{-7}`$ to
      $`5\times10^{-9}`$ on the complex one.
    - $`|2T_1/B-1|\le5\times10^{-9}`$.
    - Control: points with $`\beta<0`$ running into $`T_2`$'s strict
      transform give up to $`4\times10^7`$, and fail as required.
  - *$`I`$.* On 3 031 random chain points with $`|x_0^2-\mu|\ge10`$,
    $`\min1/|B|=1.000`$. Control: $`\rho=\alpha^2`$ gives $`10^{-8}`$.
  - *The torus term at $`T_\infty`$* ($`\eta=0.2`$, $`p=-0.3`$):
    $`\alpha D(\alpha)`$ decreasing, with the value at $`10^4`$ at most 1%
    of that at $`10^2`$.
    - Control: without $`1/(x_{01}^2x_{02}^2)`$ the slope is $`+0.20=\eta`$,
      and it fails as required.
    - The $`t`$-integral is $`B(\tfrac12,\eta)`$ in closed form.
  - *Correct values.* Run 4 printed $`5.19\times10^{-7}`$ at $`10^4`$, a
    quadrature error that the internal review found. The values are
    $`2.57\times10^{-3}`$, $`4.11\times10^{-5}`$ and $`6.52\times10^{-7}`$,
    slopes $`-1.795`$ and $`-1.800`$, against $`-2+\eta=-1.8`$. This was
    recomputed after the review with breakpoints at every decade, and
    agrees with the review's own code. The criterion passes with either
    set of values.
- *Internal review, with its own code.*
  - It reproduced run 4. It reran it with admissible parameters, which
    run 4 did not use in four places:
    - $`r_0=0.02`$ is above $`R_Y/(5(1+A_1))`$;
    - part 1's second region got the cap instead of $`r_0`$;
    - $`|\rho|=0.03`$ instead of $`R\nu_1`$;
    - G's lip ends were uncapped.

    The rerun agrees.
  - It checked the $`P_0`$ chart in closed form to $`10^{-30}`$ at
    $`T=1.7`$ and 0.6.
  - It found the uncapped circle's $`\beta^*`$: 0.012684, against 0.012687
    predicted.
  - G at $`(\eta,p,T)=(0.35,-0.6,0.6)`$ gave slopes $`-1.64`$ to
    $`-1.65`$, against $`-1.65`$, converging to the analytic constant.
  - $`L_3`$'s rate: slopes 1.947 and 1.498, against 1.95 and 1.50.
  - Two of its own criteria failed as written, and are kept:
    - one asked for $`T_4\to(B+T)/2`$ at $`w=c=0`$, but the correct limit
      also needs $`d=u=0`$;
    - one asked for G's constant within 2%. It was 0.971, short by the
      cut-out region of part 1.
- *In the repository*, `test_keyhole_chain_ends_meet_only_positive_divisors`
  (`twisted_cycle.chain_point_boundary`, `boundary_orders`) repeats five of
  the families, the $`P_0`$ chart with its control, and the check at $`I`$
  with its control.

*Record.*
- *Runs 1 and 2 passed but are superseded.* They used an extra coordinate
  independent of $`\rho`$. One of run 1's families was not on the chain,
  and supported a wrong claim that $`I`$ is met.
- *Run 3 failed* on a precision criterion that 40 digits could not meet,
  and on $`I`$ ($`\min1/|B|=0.20`$). Its model used R's uncapped circle
  everywhere. Run 4 used the repository's radii; the review judged that a
  correction, not tuning.
- *Run 3's first execution* hit its own time limit before printing
  anything.
- *A first draft of this proposition* claimed that $`\bar K`$ meets $`I`$,
  blew up $`L_3`$ in $`\bar X`$, and called a fixed-$`r`$ circle's limit
  complex.
- *The internal review* also corrected:
  - the "0" entries for circles near $`L_3`$ and $`P_1`$, which were not
    orbits of the action;
  - the corollary's domain ($`K`$ against $`K'`$);
  - the missing ends of part 2's complex chains;
  - the empty slices;
  - "the slowest rate", now "the weakest bound";
  - and the statement and proof of Lemma W.

**Lemma V (torus terms of chains on which the form vanishes).** Keep the
setting of Lemma W. Near a boundary point let the actions of $`J`$ be
coordinate rotations: in a holomorphic chart $`(f_J,g)`$,
$`f_j\mapsto e^{i\theta_j}f_j`$ for $`j\in J`$, with
$`g=(g_1,\dots,g_{5-|J|})`$ fixed. Lemma W's bound assumes this too. Let
$`F`$ be one piece of $`C`$, and $`\Gamma=\Gamma^J_\varepsilon(F)`$.

1. *The torus term is an integral of $`dg`$ over $`\Gamma`$.* With
   $`\Omega=\prod_{j\in J}f_j^{\lambda_j-1}H\,df_J\wedge dg`$,

   ```math
   \int_{T^J\ltimes\Gamma}\Omega=\pm\, i^{|J|}\int_{[0,2\pi]^J}\int_\Gamma\prod_{j\in J}\big(e^{i\theta_j}f_j\big)^{\lambda_j}\,(H\circ\mathrm{rot}_\theta)\;d\theta_J\wedge dg|_\Gamma .
   ```

   Lemma W's bound follows from it. For complex $`\lambda_j`$ it gains a
   factor $`e^{O(|\operatorname{Im}\lambda|)}`$.
2. *Conditions for 0.* The term is 0 if $`dg|_\Gamma=0`$, that is, if
   $`dg(T_x\Gamma)`$ spans a complex space of dimension below $`5-|J|`$ at
   almost every $`x\in\Gamma`$. Condition (i) or (iii) gives that, and
   (ii) gives 0 directly.
   - (i) *Orbits.* $`\Gamma`$ is a union of orbits of the action of some
     $`j\in J`$. Then $`dg`$ kills a tangent vector of $`\Gamma`$.
   - (ii) *An invariant hypersurface.* $`F`$ lies in a complex hypersurface
     that the actions of $`J`$ preserve. Then the sweep lies in it (at its
     smooth points), and Lemma J makes the swept integral 0. This needs no
     chart and no holomorphy of the actions.
   - (iii) *Real functions.*
     - The complex span of $`T_xF`$ has dimension at most 4 (Lemma J).
     - Every $`f_j`$ with $`j\in J`$ is real on $`F`$.
     - $`(f_j)_{j\in J}:F\to\mathbb R^{|J|}`$ has rank $`|J|`$ along
       $`\Gamma`$.

     For $`|J|=1`$, Sard gives the rank for almost every $`\varepsilon`$,
     at both values $`\pm\varepsilon`$. That is enough, since the period
     of $`\operatorname{reg}_\varepsilon C`$ does not depend on
     $`\varepsilon`$. For $`|J|\ge2`$ the rank must be checked, because
     the diagonal $`(\varepsilon,\dots,\varepsilon)`$ is a null set.

*Proof.*
1. Put $`\Psi(\theta,x)=\mathrm{rot}_\theta(x)`$. Then
   $`\Psi^*f_j=e^{i\theta_j}f_j`$,
   $`\Psi^*df_j=e^{i\theta_j}(if_j\,d\theta_j+df_j|_\Gamma)`$ and
   $`\Psi^*dg=dg|_\Gamma`$. A term with fewer than $`|J|`$ factors
   $`d\theta`$ has degree above $`\dim\Gamma=5-|J|`$ on $`\Gamma`$, so it
   vanishes.
2. (i) and (ii) are as stated. For (iii), let
   $`W=\operatorname{span}_{\mathbb C}T_x\Gamma`$.
   - The $`df_j`$ are complex-linear and vanish on $`T_x\Gamma`$, so they
     vanish on $`W`$.
   - Choose $`N_k\in T_xF`$ with $`df_j(N_k)=\delta_{jk}`$. Then
     $`\operatorname{span}_{\mathbb C}T_xF=W+\mathbb C\{N_k\}`$, and the sum
     is direct, because $`df_J`$ is injective on $`\mathbb C\{N_k\}`$ and zero
     on $`W`$.
   - So $`\dim W\le4-|J|`$, and $`dg(W)`$ has dimension below $`5-|J|`$.
   - Lemma J's bound holds at almost every point of $`F`$. By the coarea
     formula it then holds at almost every point of $`\Gamma`$, for almost
     every $`\varepsilon`$.
   - On a piecewise smooth chain the argument runs on each smooth
     stratum. At the orbifold points it runs on the double cover, where
     $`f_j`$ must be real on the lift. $`\blacksquare`$

**Proposition W's actions, corrected.** Proposition W's action $`b`$
($`m`$ rotated at fixed $`(\alpha,\beta,\kappa,\nu)`$) breaks Lemma W's
conditions where it acts together with another action:
- Along $`L_3`$ it changes $`u_3=b\alpha-\rho`$, because $`\rho`$ contains
  $`m^2`$. So it does not preserve $`|f_3|`$, and it does not commute with
  $`c`$.
- At $`T_\infty`$ it does not commute with $`a`$. The two act together at
  $`\{T_\infty,Y\}`$.
- Near $`P_0`$ it changes $`B=\beta+\rho/\alpha`$, so it does not preserve
  $`|N|=|B|^{1/2}`$, the function of $`E_{12}`$ there.

The orders in Proposition W's table do not depend on the choice of
actions.

*The fix.* Use one chart, $`(\alpha,B_\chi,\kappa,\nu,m)`$, with
$`B_\chi=\beta+\chi\rho/\alpha`$. Here $`\chi=\chi(|\alpha|/\varepsilon^{3/2})`$
is a cut-off with $`\chi=1`$ for $`|\alpha|\ge\varepsilon^{3/2}`$ and
$`\chi=0`$ for $`|\alpha|\le\varepsilon^{3/2}/2`$. The actions are:

| Divisor | Action | Diagonal in |
| --- | --- | --- |
| $`Y`$ | $`\tilde b`$: $`m\mapsto e^{i\theta}m`$ | $`(\alpha,B_\chi,\kappa,\nu,m)`$ |
| $`T_\infty`$ ($`a`$) | $`(\alpha,\kappa,\nu,m)\mapsto e^{-i\theta}(\alpha,\kappa,\nu,m)`$, $`B_\chi`$ fixed | the same |
| $`E_{12}`$, along $`L_{12}`$ and at $`P_0`$ | $`(B_\chi,\kappa,\nu,m)`$ with weights $`(2,1,1,1)`$, $`\alpha`$ fixed | the same |
| $`I`$ | all five scaled by $`e^{i\theta}`$ | the same |
| $`T_3`$ (where $`\chi=1`$ this is both $`c`$ and $`d`$) | $`1-B_\chi=u_3/\alpha\mapsto e^{i\theta}(1-B_\chi)`$ | $`(\alpha,1-B_\chi,\kappa,\nu,m)`$ |
| the corner divisor over $`x_3`$ | all five of $`(\alpha,1-B_\chi,\kappa,\nu,m)`$ scaled by $`e^{i\theta}`$ | the same |

- *What the actions preserve.*
  - Each action fixes $`|\alpha|`$, so $`\chi`$ is invariant.
  - Actions that act together commute: $`T_3`$'s rotation is about
    $`B_\chi=1`$ and $`E_{12}`$'s about $`B_\chi=0`$, and $`P_1`$, $`P_0`$
    are different points.
  - The tube functions are the moduli of monomials in these coordinates,
    each used only near its divisor:
    - for $`Y`$: $`|m|`$, $`|m/\alpha|`$ near $`T_\infty`$, and $`|m/\kappa|`$
      (and so on) on $`E_{12}`$'s charts;
    - for $`T_\infty`$: $`h(|B_\chi|)/|\alpha|`$, with $`h(b)=\max(1,b/2)`$.
      This is $`|1/\alpha|`$ on every range of $`B`$ in the checked rows
      ($`|B|\le1.6`$);
    - for $`E_{12}`$: the weighted norm of $`(B_\chi,\kappa,\nu,m)`$. At
      $`P_0`$, in the chart $`(w,B,c,d,u)=(1/\alpha,B,\kappa w,\nu w,mw)`$, it
      is $`N_E=\max(|B|^{1/2},|w|\,\|(\kappa,\nu,m)\|)`$, and $`Y`$'s function
      there is $`|m||w|/N_E`$ (on $`F_0`$, $`e_m|w|^{1/2}`$ with
      $`e_m=m/\sqrt\rho`$);
    - for $`T_3`$: $`|1-B_\chi|`$, localised near $`T_3`$;
    - for the corner over $`x_3`$: $`|\alpha|`$;
    - for $`I`$, which only $`F_0`$ reaches:
      $`N/(|\alpha B_\chi|+(1-\chi)(|\kappa^2+\nu^2|+|m|^2))`$ with
      $`N=\max(|\alpha|,\|(\kappa,\nu,m)\|)`$. On $`F_0`$ this is $`N/\rho`$
      for every $`\chi`$. Near $`I`$, $`Y`$'s function is $`|m|/N`$; where
      $`|\alpha|`$ is the larger it is $`|m/\alpha|`$, as near $`T_\infty`$.
      These are $`I`$'s and $`Y`$'s functions on $`F_0`$ and its sweeps,
      where $`|\beta|`$ stays far below $`\rho`$, not near $`I`$ in general.

    Here $`\|(\kappa,\nu,m)\|^2=|\kappa|^2+|\nu|^2+|m|^2`$. The actions of
    $`Y`$, $`T_\infty`$, $`E_{12}`$ and $`I`$ multiply
    $`(\alpha,B_\chi,\kappa,\nu,m)`$ by unimodular factors, so they preserve
    every tube function. The actions of $`T_3`$ and of the corner act on
    $`1-B_\chi`$, and are used only where $`|B_\chi|<2`$, where $`h=1`$.
    Where a maximum switches, the tube is Lipschitz rather than smooth. The
    slices are piecewise smooth and the switch lies inside them, so no
    chain pieces are added.
    - *Corrections.* As first written, this list gave $`|1/\alpha|`$ for
      $`T_\infty`$ everywhere and no function for $`I`$. Near $`I`$,
      $`|1/\alpha|=|1/B|\cdot|B/\alpha|`$ is the product of $`I`$'s function
      and $`T_\infty`$'s, so it is not a tube function there. The draft of
      this correction had two errors, found in internal review: $`I`$'s
      function $`N/|\alpha B_\chi|`$, which is infinite on $`F_0`$ where
      $`\chi=0`$; and $`|w|^{1/2}`$ in place of $`|w|`$ at $`P_0`$, which
      put $`Y`$'s cut at $`e_m\ge\varepsilon`$ instead of
      $`e_m\ge\sqrt\varepsilon`$.
- *Only $`Y`$ near $`\alpha=0`$.*
  - At $`\alpha=0`$, $`X_2=X_3=-\rho`$ and $`X_1=-(\beta+\rho)`$. The
    chains meet $`\alpha=0`$ only where $`|\rho|`$ is bounded below:
    - $`\rho\ge r_{\rm cap}`$ on the annuli between circles;
    - $`|\rho|\ge r_0`$ on the $`\beta=0`$ face;
    - $`\rho\ge r_\alpha`$ on $`H\times E_{0\pm}`$;
    - Lemma S′'s discs on $`F_0`$;
    - $`\alpha`$ bounded below at $`\rho\to0`$ on the solid chains
      (Proposition W).

    So only $`Y`$ vanishes there.
  - Next to the corner over $`x_3`$, outside the tube around $`(2,3)`$,
    $`|\alpha/b|=|U+\beta P|`$ is bounded below. So on the corner's
    $`\varepsilon`$-slices $`|\alpha|\asymp\varepsilon\gg\varepsilon^{3/2}`$,
    where $`\chi=1`$.
- *The orbits stay in the complement.*
  - Where $`\chi>0`$, $`\tilde b`$ moves $`\beta`$ by
    $`|(1-e^{2i\theta})\chi m^2/\alpha|\le4\varepsilon^{1/2}`$ on the
    $`Y`$ slice.
  - So $`X_1`$ and $`X_4`$ move by $`O(\varepsilon^{1/2})`$, and $`X_2`$ and
    $`X_3`$ by $`O(\varepsilon^2)`$. Near $`\alpha=0`$, $`|\beta+\rho|`$
    and $`|X_4|`$ are bounded below on the chains.
  - So for $`\varepsilon`$ below an explicit threshold the orbits stay in
    $`X`$.
- *Where $`\chi=1`$ or $`\chi=0`$* the chart is holomorphic: $`\tilde b`$
  fixes $`(\alpha,B,\kappa,\nu)`$, respectively $`(\alpha,\beta,\kappa,\nu)`$,
  and Lemma V applies.
- *In the zone between, the term is estimated directly,* because there
  the chart is not holomorphic in $`\alpha`$, and Lemma W's bound
  presupposes that it is.
  - The pull-back is
    $`\Psi^*\Omega=(e^{i\theta}m)^{2\eta-1}G\,ie^{i\theta}m\,d\theta\wedge d\alpha\wedge d\beta_\theta\wedge d\kappa\wedge d\nu`$,
    with
    $`d\beta_\theta|_\Gamma=d\beta|_\Gamma+(1-e^{2i\theta})\,d(\chi m^2/\alpha)|_\Gamma`$.
  - The first part is as where $`\chi\in\{0,1\}`$.
  - The second part lives in the zone, whose $`\alpha`$-area is
    $`O(\varepsilon^3)`$, with $`|d(\chi/\alpha)|=O(\varepsilon^{-3})`$. So
    it is $`O(\varepsilon^{2+2\eta})`$, for real and for complex $`m`$.

**Proposition W′ (the faces of $`\tilde R`$, $`C_{\rm tube}`$ and $`F_0`$).**
Keep the hypotheses of Proposition W: edge piece $`0<\beta<1`$ (the other
by Lemma O), $`0<\eta<\tfrac12`$, $`-1<p<0`$, and the corrected actions.
Take the following chains:
- the J1 faces of Proposition P′. These are the annuli between two circles
  about one zero (the change from $`r_0`$ to the cap, the changes of tube
  radius at $`\beta=R`$ and $`b=R_x`$), the jumps over the outer
  boundaries, and the interface sweeps at real radial values;
- the J2 faces:
  - Lemma M's side faces;
  - the interface sweeps at complex radial values (the cut $`\nu=\nu_1`$ in
    part 1, $`P=A_1`$ in part 2, the $`(3,4)`$-region's $`c=c_1`$);
  - the moving lip ends $`\alpha/b=A_3`$ and $`\alpha/\lambda=A_3`$;
  - $`C_{\rm tube}`$'s side faces;
- the faces at $`\beta=0`$:
  - $`D_{R\nu_1}(\rho)\times\{n=0\}`$, the side face of part 1's
    $`\rho`$-chart;
  - $`H\times E_{0+}`$, the region between Lemma S′'s keyhole and R′'s at
    $`\beta=0^+`$. This is Proposition P′'s vertical part $`V`$, since the
    base of the edge piece has a boundary only at $`\beta=0`$; at
    $`\beta=1`$ the keyholes leave every compact set;
- $`F_0`$;
- $`C_{\rm tube}`$.

Their torus terms are as in the table of part 2. Each is identically 0 or
a positive power of $`\varepsilon`$.

1. *The ends.* Beyond those of the solid chains, the new ends are:
   - the corner divisor over $`x_3`$, at the centres of part 2's discs,
     with $`\lambda=2\eta`$;
   - $`E_{12}`$ along $`L_{12}`$ at finite $`\alpha`$. This is reached at
     the centres of part 1's discs, and by $`F_0`$ and $`H\times E_{0+}`$ at
     $`\rho\to0`$. They keep away from the cusps: Lemma S′'s discs have
     radius about $`\theta_1`$ there, while $`\alpha_3\to0`$ and
     $`\alpha_4\to-1`$;
   - $`I`$, reached by $`F_0`$ alone ($`\rho\gg|\alpha|`$), with
     $`\lambda=4-2\eta`$.

   No face meets the strict transforms of $`T_1`$, $`T_2`$ or $`T_4`$.

   *Which J1 faces reach infinity.* Only $`H\times E_{0+}`$. The others are
   annuli about one zero with bounded radii, or lie in part 2, where
   $`\alpha/b\le A_3`$ bounds $`\alpha`$.

   *$`F_0`$ at infinity avoids $`T_3`$ and $`T_4`$.*
   - If $`\rho`$ stays bounded, $`B=\rho/\alpha\to0`$: that is $`P_0`$.
   - Outside Lemma S′'s disc around $`\alpha_3=\rho`$,
     $`|1-B|=|\alpha-\alpha_3|/|\alpha|\ge\theta_1D/(\rho+\theta_1D)`$.
     Here $`D=\rho(1+1/T)-2\kappa C/T+1\ge\rho`$ for
     $`\rho\ge(C+T)^2\approx14.8`$, so $`|1-B|\ge\theta_1/(1+\theta_1)=0.2`$.
   - With $`\delta=|\alpha_4+\rho/T|=|1-2\kappa C/T|`$, outside the disc
     around $`\alpha_4`$,
     $`|B+T|\ge T(\theta_1D-\delta)/(\theta_1D+|\alpha_4|)`$. This tends to
     $`\theta_1(T+1)/(1/T+\theta_1(1+1/T))\approx0.685`$.
2. *The torus terms.* Rows marked "zone" have the extra
   $`O(\varepsilon^{2+2\eta})`$ where $`0<\chi<1`$.

   | Chain | End, $`J`$ | Term | Status |
   | --- | --- | --- | --- |
   | J1 annuli | $`Y`$ | 0 by (iii): $`m`$ is real at real base points; zone | proved; zone checked |
   | J1 annuli | infinity | not met | argued |
   | J2 faces | corner over $`x_3`$, $`\{E\}`$ | $`O(\varepsilon^{1+2\eta})`$: the corner's scaling differs from each chart's radial rotation by $`O(\varepsilon)`$, and under the rotation the slice is a union of orbits, (i). $`Y`$ or $`T_3`$ in $`J`$ adds $`2\eta`$ or $`-p`$ to the exponent | argued |
   | J2 faces | $`Y`$ | $`O(\varepsilon^{2+2\eta})`$: $`\Gamma`$ contains the complex radial line up to $`O(\varepsilon^2)`$, and a holomorphic form vanishes on $`(X,iX,\dots)`$ | checked |
   | Lip ends near $`L_3`$ | $`T_3`$ | $`O(\varepsilon^{1+\eta-p})`$ | checked |
   | Part 1's faces $`\nu=\nu_1`$ and $`n=0`$ | $`E_{12}`$, along $`L_{12}`$ and at $`P_0`$ | 0: in each chart of $`E_{12}`$ the coordinates other than $`\alpha`$ are, on these faces, functions of $`\alpha`$ and of two real fibre parameters, so $`dg\vert_\Gamma=0`$ | proved; checked |
   | Other J2 faces at $`E_{12}`$ ($`C_{\rm tube}`$'s, next to the near corner) | $`E_{12}`$ | $`O(\varepsilon^{2\eta})`$ | argued |
   | Part 1's J2 faces, lips | $`T_\infty`$ near $`P_0`$ | $`O(\varepsilon^3)`$ | argued |
   | $`D_{R\nu_1}(\rho)\times\{n=0\}`$ | $`E_{12}`$ | 0 by (ii): $`E_{12}`$'s action preserves $`\beta=0`$ | proved; checked |
   | the same | $`Y`$; $`\{E,Y\}`$ | $`O(\varepsilon^{2+2\eta})`$: $`\tilde b`$ leaves $`\beta=0`$ by $`O(\varepsilon^2/\vert\alpha\vert)`$ | checked (on the half $`\operatorname{Re}\rho\ge0`$) |
   | the same | $`T_\infty`$ at $`P_0`$; $`\{\infty,E\}`$ | $`O(\varepsilon^3)`$, from the tilt of $`w`$ alone; $`O(\varepsilon^{4+\eta})`$ | checked |
   | the same | near $`P_0`$: $`\{\infty,Y\}`$; $`\{E,Y\}`$; $`\{\infty,E,Y\}`$ | $`O(\varepsilon^{3+\eta})`$; $`O(\varepsilon^{4+4\eta})`$; $`O(\varepsilon^{4+2\eta})`$ (not in the table as first written) | counted; the first and last checked. The middle one failed its run in double precision; at 40 digits its density matches the count pointwise |
   | $`H\times E_{0+}`$ | $`T_3`$ at $`P_1`$ | $`O(r_{\rm cap}^{\eta-2}\varepsilon^{3-\eta-p})`$ | checked |
   | the same | $`\{\infty,3\}`$ at $`P_1`$ | $`O(\varepsilon^{3-\eta-p})`$ | checked |
   | the same | $`T_\infty`$, generic $`B`$ | $`O(\varepsilon^{2-\eta})`$, as $`F_0`$ | checked |
   | the same | $`E_{12}`$; $`\{E,Y\}`$ | 0 by (ii); as $`F_0`$ | proved; as $`F_0`$ |
   | the same | $`Y`$ | 0 by (iii); zone | proved; zone argued |
   | $`H\times E_{0-}`$ (the piece $`-T<\beta<0`$) | $`T_4`$ at infinity | the mirror of the $`T_3`$ row, with $`\lambda_4=p`$, for $`0<p<1`$ (Lemma O) | argued |
   | $`F_0`$ | $`Y`$ | 0 by (iii) where $`\chi=1`$ ($`m`$ is real) and by (ii) where $`\chi=0`$ ($`b`$ preserves $`\beta=0`$); zone | proved; checked; zone checked |
   | $`F_0`$ | $`E_{12}`$ along $`L_{12}`$ | 0 by (ii) | proved; checked |
   | $`F_0`$ | $`\{E,Y\}`$ | 0 by (iii) in the $`\kappa`$- and $`\nu`$-charts, where $`(\kappa,m/\kappa)`$ has rank 2; $`O(\varepsilon^{2+4\eta})`$ in the $`B`$-chart ($`\vert\alpha\vert\lesssim3`$): the first count, $`O(\varepsilon^{4\eta})`$, holds but is not sharp | proved; checked |
   | $`F_0`$ | $`I`$ | 0 by (ii): the scaling preserves $`\beta=0`$ | proved; checked |
   | $`F_0`$ | $`\{I,Y\}`$ | $`O(\varepsilon^6)`$. Where $`\|(\kappa,\nu,m)\|\ge|\alpha|`$ and $`\chi\in\{0,1\}`$ it is 0: the slice conditions involve only the real $`\kappa,\nu,m`$, so the swept chain is the image of four complex parameters. In the zone there it is $`8(2\pi)^3T^{-p}\varepsilon^6(1-\varepsilon^2)`$. Where $`|\alpha|`$ is the larger, the exponents add to 4 and $`\tilde b`$ leaves $`\beta=0`$ by $`O(\varepsilon^2)`$ (see below) | proved; counted (the count registered first failed); zone checked |
   | $`F_0`$ | $`T_\infty`$, generic $`B`$ | $`O(\varepsilon^{2-\eta})`$, uniformly up to $`I`$ ($`2\le\vert B\vert\le1/\varepsilon`$: density $`\varepsilon^{2-\eta}\vert B\vert^{2\eta-5}`$) | checked |
   | $`F_0`$ | $`T_\infty`$ near $`P_0`$ | $`O(\varepsilon^{2-\eta})`$ | checked |
   | $`F_0`$ | $`\{\infty,Y\}`$ | $`O(\varepsilon^2)`$, uniformly up to $`I`$ | checked |
   | $`F_0`$ | $`\{\infty,E\}`$ at $`P_0`$ | $`O(\varepsilon^{2+\eta})`$ | checked |
   | $`F_0`$ | near $`P_0`$: $`\{\infty,Y\}`$; $`\{E,Y\}`$; $`\{\infty,E,Y\}`$ | $`O(\varepsilon^2)`$; $`O(\varepsilon^{2+4\eta})`$; $`O(\varepsilon^{2+2\eta})`$ (not in the table as first written) | counted; checked |
   | $`F_0`$ | $`\{I,\infty\}`$ | only where $`|\alpha|`$ is the larger; $`O(\varepsilon^{6-3\eta})`$: the exponents add to $`5-4\eta`$, and the slice lies within $`O(\varepsilon^{1/2})`$ of $`Y`$ (see below). $`B\to\infty`$ keeps $`T_3`$, $`T_4`$ away | counted; checked |
   | $`F_0`$ | $`\{I,\infty,Y\}`$ | $`O(\varepsilon^{6-2\eta})`$ | counted; checked |
   | $`C_{\rm tube}`$ | $`Y`$ only | $`O(\varepsilon^{2\eta})`$ | checked |

   The derivations:
   - *$`F_0`$ at $`T_\infty`$.* No action at $`T_\infty`$ preserves
     $`\{\beta=0\}`$, because that hyperplane is tangent to $`T_\infty`$: at
     $`P_0`$ its strict transform is $`w=v\cdot v`$, and at a generic
     $`P_B`$ it is $`Bw=c^2+d^2+u^2`$.
     - At a generic $`B`$, on $`|w|=\varepsilon`$,
       $`|dg|_\Gamma|=\varepsilon^4\rho\,|d\varphi\,d\kappa\,d\nu\,dm|`$. So
       $`V=O(\varepsilon^{1+\eta})`$, and the term is
       $`O(\varepsilon^{2-\eta})`$.
     - Near $`P_0`$, $`v=\hat e\sqrt w`$ and $`N=\sqrt{\rho w}`$, with
       $`\hat e`$ a real unit vector. This gives
       $`|dg|_\Gamma|\asymp\varepsilon^2\rho^{-1/2}`$ and
       $`|H|\asymp|N|^{2\eta-1}|v_u|^{2\eta-1}`$, so
       $`V\asymp\varepsilon^{1+2\eta}\int_\varepsilon^{\delta/\varepsilon}\rho^{\eta-1}d\rho=O(\varepsilon^{1+\eta})`$.
     - At $`\{\infty,Y\}`$, $`m=1`$ on the slice. There
       $`|dg|_\Gamma|\asymp\varepsilon^3\rho`$ over $`\rho\asymp1/\varepsilon`$,
       so $`V=O(\varepsilon)`$.
   - *The $`\beta=0`$ face at $`P_0`$.* The same chart, with $`\rho`$ in the
     disc and $`w`$ nearly real. The term comes only from the tilt of
     $`w`$.
   - *$`H\times E_{0+}`$ at $`P_1`$.* On $`|1-B|=\varepsilon`$ the region
     needs $`\rho\ge r_{\rm cap}/\varepsilon`$. There:
     - $`|z^p|\asymp\varepsilon^{-p}`$;
     - $`\prod|X_i|\asymp\rho^4\varepsilon`$;
     - the swept volume is $`\asymp\varepsilon^2\rho`$.

     The density $`\varepsilon^{1-p}\rho^{\eta-3}`$, integrated from
     $`r_{\rm cap}/\varepsilon`$, gives
     $`r_{\rm cap}^{\eta-2}\varepsilon^{3-\eta-p}`$. This also confirms
     Proposition W's argued row for the capped circles.
   - *$`F_0`$ at $`I`$.* Where $`|\alpha|`$ is the larger, the chart of
     $`I`$ is $`(1/B,\beta/\alpha,\kappa/\alpha,\nu/\alpha,m/\alpha)`$ (the
     inversion $`x\mapsto x/(\alpha B)`$, then the blow-up of $`I`$).
     $`T_\infty`$'s strict transform is
     $`\beta/\alpha+(\kappa^2+\nu^2+m^2)/\alpha^2=0`$, and $`z\to1/T`$.
     - $`\{I,Y\}`$: $`\tilde b`$ fixes $`1/B`$, $`\kappa/\alpha`$,
       $`\nu/\alpha`$ and $`\beta/\alpha+(m/\alpha)^2`$, so it moves
       $`\beta/\alpha`$ by $`(m/\alpha)^2(1-e^{2i\theta})=O(\varepsilon^2)`$.
       On the slice $`A=|\alpha|`$ runs from $`1/\varepsilon`$ to
       $`1/(2\varepsilon^2)`$, with $`\rho=A/\varepsilon`$ and
       $`m=\varepsilon A`$. The Jacobian is $`m|B|\varepsilon^2A^2`$ exactly
       (the terms in $`A/\varepsilon`$ cancel), and
       $`|G|=T^{-p}m^{2\eta-1}\rho^{-4}(1+O(\varepsilon))`$. So this part is
       $`(2\pi)^4T^{-p}\varepsilon^6[1-(2\varepsilon)^{1-2\eta}]/(1-2\eta)`$
       to $`O(\varepsilon)`$.
     - In the zone of the other region ($`\rho=\varepsilon^{-2}`$, $`m=1`$,
       $`\varepsilon^{3/2}/2<|\alpha|<\varepsilon^{3/2}`$), $`\tilde b_\chi`$
       moves $`\beta`$ by $`\chi(1-e^{2i\theta})/\alpha`$. The term is
       $`8(2\pi)^3T^{-p}\varepsilon^6(1-\varepsilon^2)`$ for any monotone
       cut-off, since $`\int\chi'=1`$ and
       $`\int_0^{2\pi}|1-e^{2i\theta}|\,d\theta=8`$.
     - $`\{I,\infty\}`$: on the slice $`|\alpha|=1/(2\varepsilon^2)`$ and
       $`\rho=1/(2\varepsilon^3)`$, so $`(\kappa,\nu,m)/\alpha`$ is
       $`O(\varepsilon^{1/2})`$; this adds $`1+\eta`$ to the exponents'
       $`5-4\eta`$. The Jacobian is $`\rho^{5/2}`$ times the area element
       of the hemisphere $`e_m\ge\sqrt{\varepsilon/2}`$, and the term is
       $`(2\pi)^4T^{-p}\rho^{\eta-2}(1-(\varepsilon/2)^\eta)/(2\eta)`$.
     - $`\{I,\infty,Y\}`$: also $`m=1/(2\varepsilon)`$; the Jacobian is
       $`m|B||\alpha|(\rho-m^2)`$, and the term is
       $`(2\pi)^5T^{-p}2^{2-2\eta}\varepsilon^{6-2\eta}(1+O(\varepsilon))`$.
   - *$`Y`$ near $`P_0`$.* With $`Y`$'s function $`|m||w|/N_E`$, which is
     $`e_m|w|^{1/2}`$ on $`F_0`$ and on the $`\beta=0`$ face, both faces
     come within $`|w|^{1/2}`$ of $`Y`$ near $`P_0`$. So they have corner
     terms with $`Y`$ there:
     - for $`F_0`$, with densities $`\varepsilon^{2+\eta}\rho^{\eta-1}/2T`$
       at $`\{\infty,Y\}`$ (integrated up to $`\rho\approx\delta/\varepsilon`$,
       where it joins the row at generic $`B`$),
       $`\varepsilon^{2+4\eta}|w|^{-2\eta}/T`$ at $`\{E,Y\}`$ and
       $`\varepsilon^{2+2\eta}/T`$ at $`\{\infty,E,Y\}`$;
     - for the $`\beta=0`$ face, from the tilt of $`w`$:
       $`\varepsilon^{3+\eta}|\rho|^{\eta-1}/2T`$,
       $`\varepsilon^{4+4\eta}|w|^{-2\eta}|\cos\arg\rho|/T`$ and
       $`\varepsilon^{4+2\eta}|\cos\arg\rho|/T`$.
   - The smallest exponents are $`2\eta`$ (at $`Y`$, on $`C_{\rm tube}`$ and
     in Proposition W's $`Y`$ row) and $`-p`$ (Proposition W, at $`P_1`$).
3. *$`F_0`$ contributes nothing.*
   - $`F_0`$ is not a cycle: $`\partial K=-\partial F_0`$ (Theorem L). So
     $`\langle\operatorname{reg}K,\Omega\rangle`$ in the corollary means
     $`\langle\operatorname{reg}(K+F_0),\Omega\rangle`$.
   - $`\int_{F_0}\Omega=0`$, since $`F_0`$ lies in $`\{\beta=0\}`$, and its
     torus terms tend to 0. So in Lemma W's
     formula for that period, $`F_0`$ adds nothing in the limit.
   - Theorem L puts $`F_0`$ beside $`K`$, and Proposition P′ lists it among
     the chains to be accounted for. Either way it adds nothing.
   - $`F_0`$ spans both edge pieces: $`D_{0+}`$ comes from $`\beta>0`$,
     $`D_{0-}`$ from $`\beta<0`$. It meets neither $`T_3`$ nor $`T_4`$, so its
     rows do not depend on the sign of $`p`$.
   - *Correction (run 34).* Part 1's list of $`F_0`$'s ends omits
     $`E_{34}`$. $`L_{34}`$ crosses $`\beta=0`$ at $`\kappa=C/(1+T)`$,
     $`\nu=m=0`$, where both keyholes shrink, so $`\bar F_0`$ meets
     $`E_{34}`$ there. It still meets neither strict transform: the removed
     discs keep $`|X_3|,|X_4|\gtrsim N^2`$. The table has no row for it, and
     Corollary D does not need one.

*Proof of the rows marked "proved".*
- Part 1 is the radii of Lemma S′, R and R′, and the inequalities written
  out.
- The proved rows are Lemma V, or the span count stated in the row. Each
  is used with the corrected actions, in a region where $`\chi=1`$ or
  $`\chi=0`$.
- The zone is the estimate given with the correction. $`\blacksquare`$

The rows marked "argued" are power counts, as in Proposition W; the rows
marked "checked" were also checked numerically. Neither kind is part of
the proof.

*What it settles.* With Proposition W, every torus term of $`\tilde R`$
outside the tubes, of $`C_{\rm tube}`$ and of $`F_0`$ is identically 0, or
a positive power of $`\varepsilon`$ by the counts given, $`F_0`$'s terms
at $`I`$ and its corners with $`Y`$ near $`P_0`$ included. The corollary's
assumptions on the faces, on $`C_{\rm tube}`$ and on $`F_0`$ are discharged
up to the six rows still marked "argued".

*What it does not settle.*
- $`F_0`$'s row at $`E_{34}`$ (part 3's correction).
- Six rows are argued rather than checked: the J1 annuli at infinity; the
  J2 faces at the corner over $`x_3`$ and at $`E_{12}`$; part 1's lips at
  $`T_\infty`$ near $`P_0`$; $`H\times E_{0+}`$ in $`Y`$'s zone; and
  $`H\times E_{0-}`$ at $`T_4`$. The checks have no models of the J2 faces.
  Corollary D, after Proposition F, does not need these rows.
- The count for $`F_0`$ at $`\{I,Y\}`$ where $`|\alpha|`$ is the larger
  was made after the count registered for it failed. It agrees with run
  5 and with the internal review's own code; no run tested it blind.
- The faces are covered family by family, not modelled one by one. Lemma
  M's side faces, the $`c=c_1`$ interface and $`C_{\rm tube}`$'s side faces
  rest on the J2 rows.
- The $`O(\varepsilon)`$ difference between the corner's scaling and each
  chart's radial rotation is not estimated in closed form.
- Weights other than $`z^p`$: Proposition F, for the weights of
  GATE_6_BOUNDS Lemma 3 with a strip wider than $`2\pi+4e`$ plus
  Proposition H's margin (the benchmark weights and the three-loop
  weight). It gives an identity of periods over the same chains,
  superposed from the identities for powers on two lines. There is no
  class identity for them as such.

*Checks* (criteria fixed before each run; the square at $`T=1.7`$ in
Proposition W's run-4 conventions; $`\eta=0.2`$, $`p=-0.3`$ unless stated;
tangent vectors by automatic differentiation).
- *Run 1.* It used Proposition W's $`b`$ at $`Y`$, with no cut-off.
  - *Lemma V pointwise.* For each family, 400 random points at
    $`\varepsilon=10^{-3}`$; the measure is the normalised determinant of
    the five swept tangent vectors.
    - It was at most $`10^{-16}`$ on eight families predicted to give 0:
      - the J1 face over $`\beta=R`$ at $`Y`$;
      - the $`b`$-chart's J2 face at the corner under its own radial
        rotation (a check of (i) only);
      - $`F_0`$ at $`Y`$, at $`E_{12}`$ along $`L_{12}`$, at $`I`$, and at
        $`E_{12}`$ near $`P_0`$;
      - the $`\beta=0`$ face at $`Y`$ and at $`E_{12}`$.
    - The three controls failed as required, with medians
      $`4.8\times10^{-2}`$, $`4.5\times10^{-4}`$ and $`2.4\times10^{-3}`$:
      - a solid lip at $`Y`$;
      - $`F_0`$ at $`T_\infty`$ under $`a`$;
      - the J1 face under $`c`$.
  - *Ends.* Eight families matched every predicted order (tolerance 0.05).
    Among them:
    - $`F_0`$ at $`C_\infty`$;
    - $`F_0`$ at $`P_0`$, where $`T_1`$ and $`T_2`$ have order 1;
    - $`F_0`$ along $`L_{12}`$, where they have order 2.

    On 20 000 random points of $`F_0`$ at infinity,
    $`\min|1-B|=0.289`$ and $`\min|B+T|=0.703`$.
  - *Decay* of the absolute torus integral $`W`$; slopes of $`\log W`$
    against $`\log\varepsilon`$, all passing:

    | Check | Slope | Predicted |
    | --- | --- | --- |
    | S1: $`b`$-chart J2 face at $`Y`$ | 2.402 | $`2+2\eta=2.4`$ |
    | S2: $`F_0`$ at $`T_\infty`$ | 1.772 | $`2-\eta=1.8`$ |
    | S4: lip end at $`T_3`$ | 1.496 | $`1+\eta-p=1.5`$ |
    | S4: the same at $`p=-0.7`$ | 1.901 | 1.9 |

    The S4 slopes differ by 0.405, against 0.40 predicted.
- *Run 2.*
  - *The action defect* (200 points near $`L_3`$ and 200 near $`P_0`$):
    - $`b`$ changed $`|u_3|`$ by a median of 7%;
    - $`b`$ and $`c`$ failed to commute by $`1.8\times10^{-4}`$ relative;
    - near $`P_0`$, $`b`$ changed $`|B|`$ by 4%;
    - $`\tilde b`$ kept $`|u_3|`$ and $`|B|`$ to $`3\times10^{-13}`$, and
      commuted with $`c`$, $`a`$ and $`E_{12}`$'s rotation to
      $`3\times10^{-16}`$.
  - *Lemma V with $`\tilde b`$*, with no cut-off: $`F_0`$ and the J1 face
    gave 0, at most $`10^{-12}`$.
  - *Decay.*
    - S3, $`F_0`$ at $`T_\infty`$ near $`P_0`$: slope 1.783, against 1.8.
    - S6, $`H\times E_{0+}`$ at $`P_1`$, with $`\varepsilon`$ from
      $`10^{-8}`$ to $`10^{-10}`$: slope 3.100, against $`3-\eta-p=3.1`$.
- *Run 3* (after the internal review), with the cut-off action:
  - S5c, $`C_{\rm tube}`$ on the tube around $`(2,3)`$, with Lemma A‴'s
    geometry ($`R_y=0.001`$, arcs $`|\varphi|\le\arccos(s/1.4)`$ about
    $`\alpha_2`$): slope 0.400, against $`2\eta`$;
  - S1 again: 2.399, against 2.4.
- *Internal review, with its own code.*
  - It recomputed S2, S3 and S6: slopes 1.772, 1.783 and 3.100, with $`W`$
    agreeing to 3 or 4 digits.
  - The zone, with the cut-off action:
    - on $`F_0`$: slope 2.400;
    - on the J1 face: 2.416;
    - against $`2+2\eta`$.
  - The $`\beta=0`$ face at $`Y`$ under $`\tilde b`$ (the half
    $`\operatorname{Re}\rho\ge0`$): slope 2.400.
  - Part 1's face $`\nu=\nu_1`$ at $`E_{12}`$ gave 0, at most
    $`2.4\times10^{-18}`$.
  - The action defect: confirmed, including $`[b,a]\ne0`$, median
    $`5.4\times10^{-5}`$.
  - The inequalities of part 1:
    - $`\min D/\rho=1.060`$;
    - $`\min|1-B|=0.213`$.
  - Two of its own criteria failed as written, and are kept. They asked
    for $`10^{-12}`$ in double precision and got $`1.1\times10^{-11}`$ and
    $`1.3\times10^{-11}`$; at 60 digits the same quantities are below
    $`10^{-56}`$.
- *In the repository*, `test_face_torus_terms_lemma_v_and_corrected_actions`
  (`twisted_cycle.boundary_action`, `sweep_normalised_determinant`, at 40
  digits) repeats:
  - the action defect and the fix;
  - four of the zero rows for $`F_0`$;
  - two controls.
- *Run 4* (four rows then argued; pass: $`W`$ decreasing and slope at
  least $`k-0.2`$):

  | Row | Slope | $`k`$ |
  | --- | --- | --- |
  | $`F_0`$ at $`\{\infty,Y\}`$ | 2.000 | 2 |
  | $`F_0`$ at $`\{E,Y\}`$, $`B`$-chart | 2.800 | $`4\eta=0.8`$ |
  | $`H\times E_{0+}`$ at $`T_\infty`$ | 1.781 | 1.8 |
  | $`H\times E_{0+}`$ at $`\{\infty,3\}`$, $`p=-0.3`$, $`-0.7`$ | 3.077, 3.477 | 3.1, 3.5 |

  The last two slopes differ by 0.400, against 0.4.
- *Run 5* ($`F_0`$ at $`I`$; slopes against counts fixed before the run,
  tolerance 0.15, at $`\eta=0.2`$ and 0.35):
  - where $`\|(\kappa,\nu,m)\|`$ is the larger and $`\chi=1`$: normalised
    determinant at most $`1.2\times10^{-19}`$ (400 points). The control,
    with the $`\ell^2`$ norm of $`(\alpha,\kappa,\nu,m)`$ in place of the
    maximum, gave a median of $`1.5\times10^{-6}`$, nonzero as required;
  - $`\{I,Y\}`$ where $`|\alpha|`$ is the larger: **failed**. The registered
    count was 4; the slopes were 5.995 and 5.972. The count above was made
    afterwards (see the record);
  - $`\{I,\infty\}`$: 5.366 and 4.937 (5.40, 4.95). $`\{I,\infty,Y\}`$:
    5.600 and 5.300 (5.60, 5.30). $`T_\infty`$ and $`\{\infty,Y\}`$ for
    $`2\le|B|\le1/\varepsilon`$: 1.767, 1.638 (1.80, 1.65) and 2.001,
    2.001 (2.00);
  - at $`p=-0.7`$ every slope moved by at most 0.001 (criterion 0.05).
- *Run 6* (three rows then argued, near $`P_0`$): $`F_0`$ at
  $`\{\infty,E\}`$ 2.188, 2.348 (2.20, 2.35); the $`\beta=0`$ face at
  $`T_\infty`$ 2.984, 2.996 (3.00) and at $`\{\infty,E\}`$ 4.188, 4.348
  (4.20, 4.35). Its $`Y`$ cut was the wrong one, $`e_m\ge\varepsilon`$;
  run 7 repeats it.
- *Internal review* of runs 4 to 6, with its own code (no shared
  functions). It reproduced the closed forms at $`I`$ to $`4\times10^{-6}`$
  or better. It found the two errors in the tube functions and the zone
  term listed above, the missing corners with $`Y`$ near $`P_0`$, and that
  run 5's 8-point rule in $`\varphi`$ left the values of $`W`$ (not the
  slopes) of $`T_\infty`$ and $`\{\infty,Y\}`$ up to $`I`$ 13.5 % and
  13.8 % low (run 7). Three limits of the checks, kept: those two slices
  include points inside Lemma S′'s disc about $`\alpha_4`$, so they bound
  the terms from above; run 4's $`H\times E_{0+}`$ at $`T_\infty`$ models
  $`0.05\le|1-B|\le0.6`$, not the whole annulus (the count covers the
  rest); and run 5's zero was sampled at $`\chi=1`$ only (the zone is run
  7's).
- *Run 7* (after the review; same rules):
  - the zone term of $`\{I,Y\}`$: within $`7.4\times10^{-4}`$,
    $`7.3\times10^{-5}`$, $`7.5\times10^{-6}`$ of
    $`8(2\pi)^3T^{-p}\varepsilon^6(1-\varepsilon^2)`$ at the three
    $`\varepsilon`$, for a linear and a smooth cut-off and both $`\eta`$;
  - run 6 with the cut $`e_m\ge\sqrt\varepsilon`$: 2.160, 2.956, 4.160
    at $`\eta=0.2`$ and 2.334, 2.981, 4.334 at 0.35. $`W`$ fell by
    0.7992 of run 6's, as predicted;
  - $`T_\infty`$ and $`\{\infty,Y\}`$ up to $`I`$ with a 96-point periodic
    rule: 1.770 and 2.005, converged to $`6\times10^{-5}`$;
  - the corners with $`Y`$ near $`P_0`$: $`F_0`$ 1.977, 2.787, 2.400
    (2.00, 2.80, 2.40) and 1.995, 3.351, 2.700 (2.00, 3.40, 2.70); the
    $`\beta=0`$ face at $`\{\infty,Y\}`$ and $`\{\infty,E,Y\}`$ 3.195,
    4.400 (3.20, 4.40) and 3.347, 4.700 (3.35, 4.70);
  - the $`\beta=0`$ face at $`\{E,Y\}`$: **failed**, 3.775 and 4.434
    against 4.80 and 5.40. Between $`\varepsilon=10^{-3}`$ and
    $`10^{-4}`$ its $`W`$ fell by $`10^{4.78}`$ and $`10^{5.33}`$. A
    diagnostic written after the failure: at 40 digits the density is 0.95
    to 1.00 of the count at all three $`\varepsilon`$, while in double
    precision at $`\varepsilon=10^{-5}`$ it scatters up to 68 times the
    count. The term comes from a tilt of relative size about $`10^{-10}`$;
  - $`F_0`$ at $`\{E,Y\}`$ in the $`B`$-chart at $`\eta=0.35`$: 3.400,
    against $`2+4\eta=3.40`$ fixed before the run;
  - nothing moved at $`p=-0.7`$ by more than 0.002.
- *In the repository*, `test_f0_torus_terms_at_infinity`
  (`twisted_cycle.tube_functions_near_infinity`, `sweep_density`,
  `face_weight`, at 40 digits): the invariance of the tube functions,
  $`I`$'s function on $`F_0`$ where $`\chi<1`$, the zero and its control,
  and the densities of $`\{I,Y\}`$ and $`\{I,\infty,Y\}`$ against the
  counts (to $`10^{-3}`$; the count first registered is off by a factor
  $`10^{-10}`$ to $`5\times10^{-6}`$).

*Record.*
- *Runs 5 to 7 and the review.*
  - The count registered for $`\{I,Y\}`$ missed the cancellation of the
    terms in $`A/\varepsilon`$.
  - A note made during run 5 gave the corrected count and predicted the
    remaining $`R_1`$ lines. The $`\eta=0.35`$ line had already printed,
    unread; only the $`p=-0.7`$ line printed afterwards, and its slope was
    already fixed by the $`p`$-independence criterion. The note's value at
    $`\eta=0.35`$, $`5.54\times10^{-15}`$, was an arithmetic slip for
    $`5.148\times10^{-15}`$ (measured $`5.147\times10^{-15}`$); as written,
    its "within 1 %" failed.
  - The draft of these additions gave $`I`$'s function as
    $`N/|\alpha B_\chi|`$ (infinite on $`F_0`$ where $`\chi=0`$), called
    $`\{I,Y\}`$ zero in the zone, used $`|w|^{1/2}`$ for $`|w|`$ at $`P_0`$,
    and missed the corners with $`Y`$ near $`P_0`$. The internal review
    found all four.
- *Two controls failed to fail.*
  - Run 1's control for $`F_0`$'s avoidance of $`T_3`$ at infinity (the
    same sampling without Lemma S′'s discs) was required to come within
    0.01 of $`B=1`$. It came only to 0.074, because random points rarely
    land near $`B=1`$. The question is now settled by the inequality in
    part 1.
  - Run 2's control for the $`\beta=0`$ face under $`\tilde b`$ was
    required to give a median of at least $`10^{-4}`$. It gave
    $`6.3\times10^{-6}`$: nonzero, but small, because the sweep leaves
    $`\beta=0`$ only by $`O(\varepsilon^2/|\alpha|)`$.
- *Run 1's S5 did not model $`C_{\rm tube}`$.* Its arc was centred at
  $`+\rho/\beta`$ instead of $`\alpha_2=-\rho/\beta`$, with the wrong
  $`\rho`$ and the wrong arc. Its slope (0.400) is withdrawn; run 3
  replaces it.
- *The internal review corrected the first draft.* The draft:
  - marked zero the J1 and $`H\times E_{0+}`$ rows at $`Y`$, which are not
    zero in the zone;
  - took $`w`$ to be real on J1 faces, whose $`\alpha`$-fibres are
    two-dimensional;
  - gave mechanism (i) for part 1's faces at $`E_{12}`$, which is the span
    count;
  - gave (ii) for $`F_0`$ at $`\{I,Y\}`$;
  - stated the change in $`\beta`$ as at most $`2\varepsilon^{1/2}`$;
  - attributed the zone to Lemma W's bound;
  - applied Sard on the diagonal for $`|J|\ge2`$;
  - called $`\alpha=-\rho/T`$ "deep inside" its disc, which fails up to
    $`\rho\approx56`$;
  - called $`F_0`$ "tame with period 0";
  - left out $`[b,a]\ne0`$, six face-and-end rows, the tube functions, and
    the argument that only $`Y`$ is met near $`\alpha=0`$.
- *The action defect* in Proposition W was found while preparing these
  checks. It does not change Proposition W's orders.

**Proposition F (weights other than $`z^p`$, by superposition).** Let both
diagonals be spacelike and $`0<\eta<\tfrac12`$. Let $`f(L)=F(e^L)`$ be
holomorphic on $`|\operatorname{Im}L|<W`$ with $`|f(L)|\le A(1+|L|)^k`$
there (GATE_6_BOUNDS, Lemma 3). Assume:
- $`W>2\pi+4e+4\arctan(2h_0/w)`$, as in Proposition H, with $`h_0/w`$
  chosen after the weight;
- what the corollary after Proposition W assumes, with the radii of T″,
  R′ and A″ chosen for the strip of $`f`$.

Take that corollary's chains:
- $`K`$;
- $`K'`$, built with R′'s keyholes (circle kept);
- the corner chains $`\tilde A_c`$;
- $`\tilde R`$.

None of them depends on the weight. Then:
1. Each is absolutely integrable against $`F\Omega`$, and
   $`\int_\Sigma F\Omega=\int_KF\Omega=\int_{K'}F\Omega=\sum_cP_F(\tilde A_c)+\int_{\tilde R}F\Omega`$,
   as an identity of periods over these chains.
2. $`P_F(\tilde A_c)`$ is $`c_c\int_{T_c}F\Omega`$, modulo boundaries and
   chains whose $`F`$-periods have at most a simple pole at $`\eta=0`$
   (Lemma T3).
3. $`\int_{\tilde R}F\Omega`$ has at most a simple pole at $`\eta=0`$.

This is not a class identity for $`F`$: $`F`$ defines no rank-one local
system.

The weights covered:
- $`\bar F^{(0)}`$, $`\bar F^{(1)}`$ and every polynomial in $`\log z`$
  (any $`W`$).
- $`\bar F^{(2)}`$ and the three-loop weight ($`W=3\pi-\delta`$).
  - This needs $`4\arctan(2h_0/w)<\pi-4e-\delta-\delta'`$, about
    $`h_0/w\le0.33`$.
  - At Lemma S′'s limit $`h_0/w=\tfrac12`$ they would not be covered.

These are the repository's benchmark weights and the published
three-loop weight. For $`z^p`$ itself the statement is the corollary.

*Proof.*
1. *Two lines of powers.* Take $`m\pi\ge W`$. Lemma 3 writes
   $`f=\int_{\operatorname{Re}p=-\sigma}c_+e^{pL}dp+\int_{\operatorname{Re}p=\sigma}c_-e^{pL}dp`$
   on the strip, with $`|c_\pm(\sigma'+i\tau)|\le Ce^{-(W-\delta')|\tau|}`$.
   Take $`\delta'<W-2\pi-4e`$ and
   $`0<\sigma<\tfrac12\min(\eta,\tfrac12-\eta,1/m)`$.
2. *Each power on the lines.* Let $`p`$ lie on either line, so $`p\ne0`$
   and $`|\operatorname{Re}p|<\min(\eta,\tfrac12-\eta)`$.
   - *$`\int_Kz^p\Omega=\int_{K'}z^p\Omega`$.*
     - Proposition P′ writes $`K=K'+\partial\big(\bigcup_bE_b\big)+V`$.
     - Each $`E_b`$ is swept by a homotopy in the $`\alpha`$-line minus
       the zeros, so Cauchy's theorem applies slice by slice.
     - $`V`$ is vertical and carries no holomorphic 5-form (Lemma J).
     - $`K`$ is absolutely integrable there (Lemma S′), and so is $`K'`$
       (R's part 3 with the circle kept, and R′). So the slice identities
       integrate over the base.
   - *$`\int_{K'}z^p\Omega=\sum_cP_p(\tilde A_c)+\int_{\tilde R}z^p\Omega`$.*
     This holds region by region, from the reduced identities:
     - R′ part 1, for $`-1<\operatorname{Re}p<1-\eta`$;
     - Lemma T3 with Theorem T, for $`|\operatorname{Re}p|<1-\eta`$;
     - A″.

     Each is analytic in $`p`$ on its range.
   - No regularisation enters. The corollary's
     $`\langle\operatorname{reg}K,z^p\Omega\rangle`$ agrees: it is
     holomorphic off the integers, and
     $`\{-1<\operatorname{Re}p<1-\eta\}\setminus\{0\}`$ is connected.
3. *Fubini on each chain.* On a chain $`X`$,
   $`|z^p|\le|z|^{\pm\sigma}e^{\Phi_X|\tau|}`$, with
   $`\Phi_X=\sup_X|\operatorname{Im}L|`$.
   - The double integral over $`X`$ and a line converges absolutely if
     $`\Phi_X<W-\delta'`$ and $`\int_X|z|^{\pm\sigma}|\Omega|<\infty`$.
   - $`\Phi_X<W`$ also makes Lemma 3's representation hold pointwise on
     $`X`$.

   The chains:
   - *$`K`$.* Lemma S′, for both signs.
     - $`\Phi_K=\pi`$ with the lips on the real ray (run 8; internal
       review, 3 600 base points).
     - For the other rays Lemma S′ allows, $`2\pi`$ ("two edges").
   - *$`K'`$ and $`\tilde R`$.*
     - R's part-3 dominating table with the circle kept
       ($`\operatorname{Re}p<1-\eta_0`$), and R′, on the geometric chain:
       two lips and the circle. Next to $`x_3`$ the circle's radius
       $`r_0(b^2+\tilde\rho)`$ tends to 0; there R's row
       $`b^{-\eta_0-\operatorname{Re}p}`$ applies.
     - The Lemma T2 regions of R's parts 1 and 2.
     - The faces of $`\tilde R`$ lie in complex hypersurfaces, so
       $`\Omega`$ vanishes on them and they carry no $`F`$-period (Lemma
       J). This covers the J1 annuli, the interface sweeps, Lemma M's side
       faces, the lip ends, $`F_0`$ and $`H\times E_{0\pm}`$.
     - $`\Phi`$ depends on the radii.
       - On R′'s keyholes next to $`x_3`$: $`\pi+0.54`$ on Lemma Q's
         admissible set at $`R_x=0.1`$, and $`\pi+0.28`$ at $`R_x=0.05`$.
       - On A″'s loops: below $`\pi`$ inside a tube of radius 0.05, and
         about 4.40 at the largest admissible radius.
       - On the circle loops of the region around $`(3,4)`$: $`\pi+1.04`$.
       - Sources: the internal review and run 8.
   - *$`\tilde A_c`$.* The compact tori, Theorem T's tails and the chains
     with one circle. They lie within the strip hypotheses of T′ and T″:
     - $`\pi+2\arcsin R+\arcsin\delta(R)+\delta_0`$ at the near end;
     - $`\pi+\delta_1`$ at the far corners.

   All these ranges are below $`2\pi`$.
   - Integrating the identities of step 2 against $`c_\pm`$ gives part 1
     from $`K`$ on.
   - The step $`\int_\Sigma=\int_K`$ is Proposition H with Lemmas S and
     S′, which are stated for these weights.
4. *Part 2* is Lemma T3. Its tubes lie within Lemma T4's distance of the
   segment.
5. *Part 3.*
   - *The contour.* $`\int_\Sigma F\Omega`$ is meromorphic near
     $`\eta=0`$, with double pole $`4M[F]`$ in the normalisation of
     GATE_6_BOUNDS section 5. This is steps A to D and Theorem M there,
     which need $`W>\Phi`$ and $`W>\pi`$.
   - *The corners.* By Lemma T3 the double pole of
     $`\sum_cP_F(\tilde A_c)`$ is that of
     $`\sum_cc_c\int_{T_c}F\Omega`$.
     - Theorems T, T′ and T″ give each torus period at $`\eta=0`$ as
       $`(2\pi i)^3M[F]`$, and the corner periods are meromorphic.
     - So that double pole is $`\kappa M[F]`$, with $`\kappa`$ independent
       of $`F`$.
   - *$`\kappa=4`$.* Take $`z^{i\tau}`$, $`\tau\ne0`$. It lies in Lemma S′'s
     range for every $`\eta`$.
     - Part 1 holds for it, and R̃'s period has at most a simple pole (R
       and R′). So its corner double pole is $`4M[z^{i\tau}]`$.
     - $`M[z^{i\tau}]=\sinh(\pi\tau)/(\pi\tau)\ne0`$.
   - *The remainder.* Subtracting,
     $`\int_{\tilde R}F\Omega=\int_KF\Omega-\sum_cP_F(\tilde A_c)`$ has no
     double pole, and it is meromorphic. $`\blacksquare`$

*What it settles.* The ledger's "weights other than $`z^p`$" (Lemma C's
scope, Lemma P, Propositions W and W′) for the weights of Lemma 3's class
with $`W>2\pi+4e+4\arctan(2h_0/w)`$. These include the benchmark weights
and the three-loop weight.
- For them the decomposition holds as an identity of $`F`$-periods over
  the same chains.
- It is a superposition, over two lines, of period identities for $`z^p`$
  continued in $`p`$.

*What it does not settle.*
- A class identity for $`F`$ itself. $`F`$ defines no rank-one local
  system, and the regularisations of Lemmas C and W are for $`z^p`$.
- Weights holomorphic only on narrower strips.
  - From $`K`$ on, the sampled chains need $`W`$ above about 4.4, which
    depends on the radii.
  - The contour needs $`W>\Phi`$ (Theorem G).
  - Lemma T4 gives the compact identity at each corner.
- Weights with poles in the strip. They add a class (CUSP_LOCAL_MODEL
  section 12).
- The finite part on the divisor over $`x_3`$ for a general $`f`$ (R′
  part 2). Exchanging the regulator limit with the $`p`$-integral needs a
  bound uniform in $`\operatorname{Im}p`$, which is not given.
- Timelike diagonals.
- The six rows of W′ that are argued rather than checked. For $`z^p`$ on
  Lemma S′'s range, Corollary D (below) does not need them.

*Checks.* Run 8, with criteria fixed before the run; the internal review,
with its own code; `twisted_cycle.im_L_ranges`.
- *The range of $`\operatorname{Im}L`$*, at $`T=0.6`$, 1.7 and 5.59.
  Run 8's registered criterion was at most $`2\pi+0.43`$ everywhere, and
  it held as written.

  | Piece | Run 8 | Internal review |
  | --- | --- | --- |
  | the tilted real line of the slice | 5.112 | 5.368 |
  | $`K`$'s keyhole, real ray | $`\pi`$ at the lips (to $`7\times10^{-15}`$), below $`\pi`$ on the circle | the same, radii up to $`0.95D`$ |
  | A″'s loops | 4.375 (whole loops of `slice_integrals`, many points off the chain) | 4.40 at admissible base points; $`\pi+1.04`$ on the circle loops around $`(3,4)`$ |
  | R′'s keyholes next to $`x_3`$ | $`\pi+0.17`$ on the default boxes | $`\pi+0.54`$ on Lemma Q's admissible set at $`R_x=0.1`$ |

  - The values on the chains are all below $`2\pi`$.
- *$`T_3`$ at positive $`p`$.* This check is not used by the proof as
  revised.
  - Run 4's row $`H\times E_{0+}`$ at $`\{\infty,3\}`$ was rerun
    unchanged at $`p=+0.1`$ and $`+0.2`$ ($`\eta=0.2`$).
  - The slopes were 2.677 and 2.577, against counts 2.70 and 2.60.
  - The slope difference from $`p=-0.3`$ was $`-0.400`$, against
    $`-0.4`$.

*Record.*
- *The keyhole charts next to $`x_3`$ use $`-z`$.*
  - `_x3_integrand`'s $`\zeta=-x_{02}^2x_{04}^2/(x_{01}^2x_{03}^2T)`$ is
    $`-z`$, to $`1.5\times10^{-14}`$.
  - This was found after run 8, when the range came out near $`2\pi`$, not
    $`\pi`$. The internal review confirmed it in all three charts.
  - For $`z^p`$ it is a constant phase, absorbed in Proposition R's
    normalisation.
  - For a general $`f`$ the physical branch is $`L_{\rm chart}-i\pi`$. No
    code evaluates a general $`f`$ there.
- *Some of run 8's samples next to $`x_3`$ were off the chain.*
  - The default $`b`$-box of `near_x3_region`, chosen for $`T`$ near 1.7,
    reaches the tube around $`(3,4)`$ at $`T=0.6`$. There the zero of
    $`x_{04}^2`$ enters the keyhole circle.
  - At those points the physical $`|\operatorname{Im}L|`$ reaches
    $`\pi+1.41`$. Principal logarithms wrapped it to the $`\pi+0.20`$ that
    was printed.
  - The internal review found this. `im_L_ranges` now keeps only the points
    where the circle meets R′'s quarter condition, and only the points of
    A″'s loops inside the tube.
  - Every call of `near_x3_region` in the tests is at $`T=1.7`$.
- *One registered prediction failed.* It asked that $`\pi`$ plus Lemma
  T4's bound at the corner tubes be at most $`\pi+0.01`$. It was 3.30 to
  3.58. The criterion was set wrongly: the function gives the proved
  bound, not the sampled excursion.
- *Two registered bounds held but were loose.* They were for $`K`$'s
  circles: $`4\pi/3`$ and $`\pi+2.24`$.
- *The internal review corrected the first draft.* The draft:
  - cited Lemma S′ for $`\int_K=\langle\operatorname{reg}K\rangle`$, which
    also needs tameness;
  - continued one identity and used another;
  - took the integrability of $`K'`$ and $`\tilde R`$ from the torus-term
    orders of W and W′. It called them all positive at $`p=0`$, against
    those texts' own "weakest bound $`\varepsilon^{-p}`$";
  - quoted $`\pi+0.20`$ next to $`x_3`$ and 4.38 on the loops, which are
    samples of part of the chains;
  - gave no range of $`\operatorname{Im}L`$ for the corner tails;
  - used dominated convergence in $`\eta`$ on lines that move with
    $`\eta`$. It also used Theorem U, whose hypothesis
    $`W>2\pi+0.8`$ is not implied;
  - claimed the finite part over $`x_3`$ for every weight of the class;
  - left the order of choices implicit ($`h_0/w`$ after the weight);
  - called the covered weights "all the physical ones".
- *The review's own failures, kept.*
  - A loop criterion failed: 4.575 against its prediction, from points off
    the chain.
  - One run crashed at radial $`5\times10^{-22}`$, where digits were
    lost.
  - Two of 180 sign checks failed, at the box off the chain.
  - It found $`\delta_1=0.393`$ against R′'s 0.39, with its own choice of
    $`\tilde R`$.

**The compactification $`\bar X^\infty`$.**
- $`\bar X^\infty`$ is Lemma C's $`\bar X`$ with the strict transform of $`C_\infty`$ blown up, with weights
  $`(2;1,1,1)`$: 2 across $`T_\infty`$, and 1 on the three directions transverse to $`C_\infty`$ inside
  $`T_\infty`$. It is not Lemma C's $`\bar X'=\bar X/\iota`$.
- The new divisor is $`E_\infty`$. Strict transforms in $`\bar X^\infty`$ are written $`\hat T_k`$,
  $`\hat T_\infty`$, $`\hat I`$, and $`\hat Z`$ for the closure of $`Z=\{\beta=0\}`$.
- *Why it is needed.* In $`\bar X`$, $`\bar Z`$ is tangent to $`T_\infty`$ along $`C_\infty`$ (Proposition
  W′: $`Bw=c^2+d^2+u^2`$), and $`\beta=B-q/w`$ is indeterminate there. So no circle action at $`T_\infty`$
  preserves $`Z`$. In $`\bar X^\infty`$ the boundary and $`\hat Z`$ cross normally wherever the chains below need
  it (checks D5, D10, D13).
- $`E_\infty`$ has exponent $`\lambda=4-2\eta`$: along it $`X_i`$ has order $`-2`$, $`m`$ order $`-1`$, and the
  Jacobian order $`-6`$, in all twelve charts that contain it (D6).
- In the charts of $`\hat I`$ (the $`\kappa`$-, $`\nu`$- and $`m`$-charts of $`I`$'s blow-up, and one chart over
  $`C_\infty`$), $`\beta=-b/(L\cdot\text{unit})`$. So $`\beta`$ is indeterminate on $`\hat Z\cap\hat I`$, and a
  chain with bounded $`\beta`$ can reach $`\hat I`$ there.

**Proposition D (a relative cycle is tame if a deformation of its exponents is).**
Let $`\bar X^\infty`$ be a compact complex orbifold with boundary divisors $`D_j`$ and a hypersurface
$`\hat Z`$. Work on the smooth covers of its charts, as in Lemma W. Let $`\mathcal L`$ be the rank-one local
system of a holomorphic 5-form $`\Omega`$ on $`X=\bar X^\infty\setminus\bigcup D_j`$, with exponents
$`\lambda_j`$, and put $`Z=\hat Z\cap X`$.

Let $`C`$ be a locally finite 5-chain in $`X`$ with $`\partial C\subset Z`$, made of finitely many pieces that
are globally subanalytic in $`\bar X^\infty`$. Let $`\mathcal M`$ be the set of divisors that $`\bar C`$ meets.
Let $`f_1,\dots,f_n`$ be rational functions on $`\bar X^\infty`$ whose divisors lie in $`\bigcup D_j`$. Put
$`M_s=\prod f_i^{s_i}`$ and $`\Delta\lambda_j(s)=\sum_is_i\operatorname{ord}_{D_j}f_i`$. Assume:
1. $`C`$ is a chain with coefficients in $`\mathcal L\otimes\mathcal L_s`$ for every $`s\in\mathbb C^n`$, where
   $`\mathcal L_s`$ is the local system of $`M_s`$. Its boundary does not depend on the monodromies: it is natural
   in the local system.
2. $`\int_C|\Omega|<\infty`$.
3. $`e^{2\pi i\lambda_j}\ne1`$ for $`D_j\in\mathcal M`$.
4. At every boundary point in the closure of $`\partial C`$, $`\hat Z`$ and the divisors through that point have
   normal crossings. Near those points, the circle actions of the regularisation are coordinate rotations in
   coordinates where $`\hat Z`$ is a coordinate hyperplane, so they preserve $`Z`$.
5. Some $`s^*\in\mathbb R^n`$ has $`\Delta\lambda_j(s^*)>0`$ for every $`D_j\in\mathcal M`$.

Then, for every small $`\varepsilon`$, $`\langle\operatorname{reg}_\varepsilon C,\Omega\rangle=\int_C\Omega`$.
In particular the sum of the torus terms, weighted by their factors $`\prod c_\lambda`$, tends to 0. Nothing is
claimed for an individual torus term.

*Proof.*
1. *The period is defined and does not depend on $`\varepsilon`$.*
   - Lemma W's construction applies to $`C`$, and to $`\partial C`$ with the same actions. By hypothesis 4, the
     regularisation of $`\partial C`$ stays in $`Z`$.
   - For $`\varepsilon'<\varepsilon`$, $`\operatorname{reg}_\varepsilon C-\operatorname{reg}_{\varepsilon'}C`$ is a
     compact chain in the punctured $`\varepsilon`$-tubes, with boundary in $`Z`$. Every boundary point near
     $`\bar C`$ lies on a divisor in $`\mathcal M`$, which is non-resonant (hypothesis 3).
   - Near a point of the closure of $`\partial C`$, with $`\hat Z=\{z_0=0\}`$ and divisors
     $`\{z_1\cdots z_r=0\}`$, the pair is $`(\Delta^*)^r\times(\Delta^{5-r},\{z_0=0\})`$. Its compact homology
     with coefficients in $`\mathcal L`$ vanishes by Künneth, since some circle factor has nontrivial monodromy.
     Away from that closure the absolute statement of Lemma W applies.
   - Mayer–Vietoris over the strata then shows that the difference is a boundary modulo chains in $`Z`$. It is
     taken over a cover by such polydiscs and by a neighbourhood $`W`$ of the closure of $`\partial C`$, with
     $`Z\cap W`$ as the relative part (excision).
   - The period is well defined on $`H_5(X,Z;\mathcal L)`$: $`d\Omega=0`$, and $`\Omega|_Z=0`$ because $`Z`$ is a
     complex 4-fold and $`\Omega`$ a holomorphic 5-form.
   - All of this holds for $`M_s\Omega`$ off the resonance set $`\mathcal R`$, the set of $`s`$ with
     $`e^{2\pi i(\lambda_j+\Delta\lambda_j(s))}=1`$ for some $`D_j\in\mathcal M`$. Hypothesis 1 is used here.
2. *Bounds on $`M_s`$.* Let $`U=\{s:\operatorname{Re}\Delta\lambda_j(s)>0\ \forall D_j\in\mathcal M\}`$. It is an
   open convex cone, it contains $`s^*`$, and $`0\in\bar U`$.
   - Cover $`\bar C\cap\bigcup D_j`$ by finitely many small polydiscs $`P`$. In each,
     $`M_s=\prod_iu_i^{s_i}\prod_{j\ni x}z_j^{\Delta\lambda_j(s)}`$, with units $`u_i`$. Only divisors through the
     centre enter, and they are in $`\mathcal M`$.
   - On each connected component of a piece of $`C`$ inside $`P`$ (there are finitely many, all subanalytic), the
     continuous branch of $`\arg z_j`$ is bounded. If its range contained an interval of length $`2\pi n`$, the
     set $`\{z_j\in e^{i\theta}\mathbb R_{>0}\}`$ would have at least $`n`$ components there. The same holds for
     $`\arg u_i`$, and for $`\arg f_i`$ on the rest of $`C`$.
   - So $`|M_s|\le c(S)`$ on $`C`$ for $`s`$ in any bounded set $`S\subset\bar U`$.
3. *The integral.* $`F(s)=\int_CM_s\Omega`$ is continuous on bounded subsets of $`\bar U`$ (dominated convergence,
   with step 2 and hypothesis 2). It is holomorphic on $`U`$ (Morera).
4. *The regularised period.* Fix $`\varepsilon`$. $`G(s)=\langle\operatorname{reg}_\varepsilon C,M_s\Omega\rangle`$
   is holomorphic off $`\mathcal R`$:
   - the chains $`C_\varepsilon`$ and $`T^J\ltimes\Gamma^J_\varepsilon`$ are compact and do not depend on $`s`$;
   - the integrands are holomorphic in $`s`$;
   - the products $`\prod c_{\lambda_j+\Delta\lambda_j(s)}`$ are meromorphic, with poles on $`\mathcal R`$.

   By step 1, $`G`$ does not depend on $`\varepsilon`$.
5. *Far out in $`U`$ the torus terms vanish.* Take $`s\notin\mathcal R`$ with
   $`\operatorname{Re}(\lambda_j+\Delta\lambda_j(s))\ge1`$ for every $`D_j\in\mathcal M`$. Such $`s`$ fill an
   open set, $`cs^*`$ plus a small ball for $`c`$ large, minus $`\mathcal R`$.
   - In Lemma W's bound for one torus term, the orbit integral gains at most
     $`e^{2\pi|J|\max|\operatorname{Im}\lambda|}`$ for complex exponents.
   - The factor $`H`$ is bounded near $`\bar C`$: divisors outside $`J`$ enter with exponent
     $`\operatorname{Re}\lambda-1\ge0`$, divisors not met are units, and the branches are bounded as in step 2.
   - $`|dg|_\Gamma|`$ is at most a constant times the $`(5-|J|)`$-volume, since the chart coordinates are bounded.
   - The family $`\{\Gamma^J_\varepsilon\}_\varepsilon`$ is globally subanalytic in $`(\varepsilon,x)`$, and
     $`\dim\Gamma^J_\varepsilon\le5-|J|`$ outside a finite set of $`\varepsilon`$. Take
     $`\varepsilon_n\to0`$ outside that set. The uniform volume bound for such a family gives
     $`\operatorname{vol}_{5-|J|}(\Gamma^J_{\varepsilon_n})\le c`$: Cauchy–Crofton, with the uniform bound on the
     number of points cut out by affine planes (Yomdin and Comte).
   - So each torus term is $`O(\varepsilon_n^{|J|})`$. Since $`\int_{C_{\varepsilon_n}}M_s\Omega\to F(s)`$ and
     $`G`$ does not depend on $`\varepsilon`$, $`G(s)=F(s)`$ there.
6. *Continuation.* $`\mathcal R\cap U`$ is a locally finite union of complex affine hyperplanes in a convex open
   set, so $`U\setminus\mathcal R`$ is connected. Hence $`G=F`$ on all of $`U\setminus\mathcal R`$.
7. *Return to $`s=0`$.* By hypothesis 3, $`0\notin\mathcal R`$. So $`ts^*\in U\setminus\mathcal R`$ for small
   $`t>0`$, and $`G`$ is holomorphic near 0. Hence
   $`G(0)=\lim_{t\to0}G(ts^*)=\lim_{t\to0}F(ts^*)=F(0)=\int_C\Omega`$. $`\blacksquare`$

*Remarks.*
- Hypothesis 1 is essential. A chain built with factors $`c_\lambda`$ (Lemma T2's circles, the corner chains
  $`\tilde A_c`$, $`\tilde R`$) is closed only for its own exponents, and stops being a cycle when $`\Omega`$ is
  deformed. So the proposition is applied to $`K`$, not to Lemma P's pieces.
- Hypothesis 5 cannot be weakened to $`\ge0`$ in this proof: a met divisor with $`\Delta\lambda=0`$ keeps its
  exponent at $`cs^*`$.

**Proposition RB (the regularising cycle through the real oriented blow-up).**
Let $`\bar X^\infty`$, $`D_j`$, $`\lambda_j`$, $`\Omega`$, $`\mathcal L`$, $`\hat Z`$, $`Z`$ be as in Proposition D:
a compact complex orbifold of dimension $`n`$ ($`n=5`$ here), $`D=\bigcup D_j`$, $`X=\bar X^\infty\setminus D`$,
orbifold charts $`\tilde U\to\tilde U/G`$ whose smooth covers carry a $`G`$ acting freely off $`D`$ (Lemma C, and
for the curve of $`\tfrac12(1,1,1,1)`$ points on $`E_\infty`$, which also lies in $`D`$), and exponents
$`\lambda_j`$ read on the covers. Let $`C`$ be a locally finite $`n`$-chain in $`X`$ with coefficients in
$`\mathcal L`$, made of finitely many pieces that are globally subanalytic in $`\bar X^\infty`$, with
$`\partial C\subset Z`$. As in Proposition D, $`\bar S`$ is the closure in $`\bar X^\infty`$ and $`\mathcal M`$ the
set of divisors that $`\bar C`$ meets. Assume:
1. $`D`$ has normal crossings (in the orbifold sense) on a neighbourhood of $`\bar C\cap D`$;
2. $`e^{2\pi i\lambda_j}\ne1`$ for $`D_j\in\mathcal M`$;
3. at every point of $`\overline{\partial C}\cap D`$, $`\hat Z`$ and the divisors through that point have normal
   crossings.

No absolute integrability and no circle actions are assumed. Then there is a class
$`\operatorname{reg}C\in H_n(X,Z;\mathcal L)`$ (singular homology with local coefficients and compact supports)
with the following properties.
1. *Construction.* It is represented by the compact relative cycle $`\phi_t(C^\sim-\beta)`$ of steps 1–6 below,
   for every small $`t>0`$ and every admissible choice of data, and it does not depend on those choices.
2. *It regularises $`C`$.* Its image in $`H^{\rm lf}_n(X,Z;\mathcal L)`$ is $`[C]`$. So wherever
   $`H_n(X,Z;\mathcal L)\to H^{\rm lf}_n(X,Z;\mathcal L)`$ is injective, it is the unique preimage of $`[C]`$; for
   $`C=K+F_0`$ and $`Z=\emptyset`$, with Lemma C, the unique preimage of Theorem L's class.
3. *Additivity and chains in $`Z`$.* $`\operatorname{reg}`$ is additive on chains that satisfy the hypotheses for the
   same $`\hat Z`$ and the same local system. If $`C`$ lies in $`Z`$ and hypothesis 3 holds at every point of
   $`\bar C\cap D`$, then $`\operatorname{reg}C=0`$. If $`C`$ is an absolute locally finite cycle, its absolute class
   maps to its relative one under $`H_n(X;\mathcal L)\to H_n(X,Z;\mathcal L)`$.
4. *Holomorphy.* In the setting of Proposition D ($`M_s=\prod f_i^{s_i}`$, $`\mathcal L_s`$, and $`\mathcal R`$ the
   resonance set of the divisors in $`\mathcal M`$), if $`C`$ is natural in the local system (Proposition D,
   hypothesis 1), then $`G(s)=\langle\operatorname{reg}C,M_s\Omega\rangle`$, with $`\operatorname{reg}C`$ built for
   $`\mathcal L\otimes\mathcal L_s`$, is holomorphic on $`\mathbb C^n\setminus\mathcal R`$.
5. *The convergent case.* If $`\operatorname{Re}\lambda_j>1`$ for every $`D_j\in\mathcal M`$, then $`\int_C|\Omega|<\infty`$
   and $`\langle\operatorname{reg}C,\Omega\rangle=\int_C\Omega`$.

*Proof.*
1. *The real oriented blow-up.* In a chart of a smooth cover with $`D=\{z_1\cdots z_k=0\}`$, put
   $`z_j=r_je^{i\theta_j}`$ for $`j\le k`$. The real oriented blow-up is
   $`\{r\in[0,\delta)^k,\ \theta\in T^k,\ z''\}`$ with $`\pi(r,\theta,z'')=(r_1e^{i\theta_1},\dots,z'')`$.
   - It does not depend on the local equations: replacing $`f_j`$ by $`uf_j`$, $`u`$ a unit, gives
     $`(|u|r_j,\theta_j+\arg u,z'')`$. These transition maps extend real-analytically to $`r_j\in(-\delta,\delta)`$,
     so the charts glue to a manifold with corners sitting in a real-analytic manifold (a collar extension), where
     subanalytic geometry applies.
   - $`G`$ preserves $`D`$, so it acts on the blown-up cover, and it acts freely there. If $`g\in G_x`$ fixed a
     point $`\xi`$ over $`x\in D`$, average a field inward to all faces near $`\xi`$ over $`\langle g\rangle`$ (a
     convex combination of inward vectors is inward, and $`g`$ permutes the faces). Its flow commutes with $`g`$, so
     $`g`$ would fix $`\phi_t(\xi)`$, a point off $`D`$ for small $`t>0`$, which contradicts freeness there. So the
     quotients glue to a real-analytic manifold with corners $`\pi:\tilde X\to X\cup O`$, defined over the
     neighbourhood of hypothesis 1. (On $`\tfrac12(1,1,1,1)`$ this is visible: $`-1`$ rotates the angle of the
     divisor's normal coordinate by $`\pi`$.)
   - Let $`O`$ be the open neighbourhood of hypothesis 1. Globally, $`\tilde X`$ is the closure of the graph of
     $`x\mapsto(s_j(x)/|s_j(x)|_h)_j`$ in the product of the unit circle bundles of the $`\mathcal O(D_j)`$ over
     $`X\cup O`$ ($`s_j`$ the canonical sections, $`h`$ a $`G`$-invariant Hermitian metric; at a self-crossing of some
     $`D_j`$, its local branches). This settles Hausdorffness.
   - $`\pi:\tilde X\to X\cup O`$ is proper and an isomorphism over $`X`$, and $`\partial\tilde X=\pi^{-1}(D\cap O)`$. Since
     $`\bar C\subset X\cup O`$, the closure $`C^\sim`$ below is compact. Over $`x\in D\cap O`$ the fibre is
     $`T^{I(x)}/G_x`$, the quotient of a torus by a free action of a finite group, with $`I(x)`$ the divisors (local
     branches) through $`x`$. Comparisons between two choices of $`O`$ use $`\tilde X`$ over $`O_1\cup O_2`$.
   - $`\mathcal L`$ extends uniquely to a local system on $`\tilde X`$ (a local model is homotopy equivalent to its
     interior); keep the name. For $`S\subset X`$, $`S^\sim`$ is the closure in $`\tilde X`$, also as a chain.

   *Admissible data.*
   - $`\bar W`$, a compact subanalytic neighbourhood of $`\bar C\cap D`$, inside the neighbourhood of hypothesis 1,
     meeting only divisors with $`e^{2\pi i\lambda_j}\ne1`$. In property 4 and in Proposition D′, $`\bar W`$ is
     chosen to meet only divisors in $`\mathcal M`$. This is possible: the other divisors are closed and miss the
     compact set $`\bar C\cap D`$.
   - $`N`$, an open neighbourhood of $`\overline{\partial C}\cap D`$ on which $`\hat Z`$ and $`D`$ have normal
     crossings (an open condition; hypothesis 3). Inside it, compact subanalytic neighbourhoods
     $`N_1\subset\operatorname{int}N_1'\subset N_1'\subset\operatorname{int}N_2\subset N_2\subset N`$ of
     $`\overline{\partial C}\cap D`$.
   - $`Y_K=\pi^{-1}(D\cap\bar W)`$ and $`A=\pi^{-1}(\hat Z\cap D\cap\bar W\cap N_1)`$, compact and subanalytic.
   - One triangulation of $`C^\sim\cup Y_K`$, compatible with $`\partial\tilde X`$, the pieces of $`C`$,
     $`(\partial C)^\sim`$ and $`A`$ (Łojasiewicz, Hironaka).
   - A field $`V`$ as in step 5.

   Chains on the triangulation (for $`C^\sim`$, $`b`$, $`\beta`$, $`\gamma`$) are simplicial, hence of finite volume.
   Pushed chains are singular ($`\phi_t`$ is only smooth).
2. *Vanishing on the boundary (Lemma RB1).* For every compact subanalytic $`B\subset D\cap\bar W`$,
   $`H_q(Y_K,\pi^{-1}(B);\mathcal L)=0`$ for all $`q`$.
   - The pair is compact and triangulable. Over $`\mathbb C`$ it suffices that
     $`H^q(Y_K,\pi^{-1}(B);\mathcal L^\vee)=0`$, and sheaf and singular cohomology agree.
   - $`p=\pi|_{Y_K}:Y_K\to D\cap\bar W`$ is proper. By proper base change (Kashiwara and Schapira, *Sheaves on
     Manifolds*, §2.6), $`(R^qp_*\mathcal L^\vee)_x=H^q(\pi^{-1}(x);\mathcal L^\vee)`$.
   - On the cover, $`\mathcal L^\vee`$ has monodromy $`e^{-2\pi i\lambda_j}\ne1`$ around the $`j`$-th circle of
     $`T^{I(x)}`$ for each $`j\in I(x)`$, because $`\bar W`$ meets only non-resonant divisors. By Künneth
     $`H^*(T^{I(x)};\mathcal L^\vee)=0`$. With complex coefficients, transfer for the free action of $`G_x`$ gives
     $`H^*(T^{I(x)}/G_x;\mathcal L^\vee)=H^*(T^{I(x)};\mathcal L^\vee)^{G_x}=0`$.
   - So $`Rp_*\mathcal L^\vee=0`$ and $`H^*(Y_K;\mathcal L^\vee)=0`$. The same argument for
     $`\pi^{-1}(B)\to B`$, whose fibres are the same full tori, gives $`H^*(\pi^{-1}(B);\mathcal L^\vee)=0`$. The
     exact sequence of the pair gives the claim.
   - No normal crossings with $`\hat Z`$ enter here.
3. *The closure and its end.* $`C^\sim`$ is a finite simplicial chain with coefficients in $`\mathcal L`$:
   - each closed simplex $`\sigma`$ is contractible, and $`\sigma\cap X`$ is $`\sigma`$ minus some closed faces, so
     the coefficient of $`C`$ on $`\sigma\cap X`$ extends uniquely to $`\sigma`$;
   - $`C^\sim|_X=C`$.

   Write $`\partial C^\sim=(\partial C)^\sim+b`$:
   - $`(\partial C)^\sim`$ is the sum of the simplices of $`\partial C^\sim`$ whose interiors lie in $`X`$;
   - $`b`$ is supported in $`C^\sim\cap\partial\tilde X\subset Y_K`$;
   - $`\partial b=-\partial(\partial C)^\sim`$ is supported in
     $`(\partial C)^\sim\cap\partial\tilde X\subset\pi^{-1}(\hat Z\cap D\cap\bar W\cap N_1)=A`$, since
     $`\partial C\subset Z\subset\hat Z`$ and $`\hat Z`$ is closed.

   So $`b`$ is a simplicial relative cycle of $`(Y_K,A)`$.
4. *The chain $`\beta`$.* By Lemma RB1 with $`B=\hat Z\cap D\cap\bar W\cap N_1`$, $`H_{n-1}(Y_K,A;\mathcal L)=0`$.
   So $`b=\partial\beta+\zeta`$, with $`\beta`$ a simplicial $`n`$-chain in $`Y_K`$ and $`\zeta`$ an
   $`(n-1)`$-chain in $`A`$. Then $`\partial(C^\sim-\beta)=(\partial C)^\sim+\zeta`$, supported in
   $`\pi^{-1}(\hat Z)`$.
5. *The push-in (Lemma RB2).* There is a smooth vector field $`V`$ on $`\tilde X`$ with compact support such that,
   in every local model of step 1, with its face coordinates $`r_j`$ (one per local branch; where $`D_j`$ has no
   self-crossing, $`r_j`$ is $`\rho_j=|s_j|_h\circ\pi`$ times a positive smooth function):
   - (a) $`dr_j(V)\ge0`$ on $`\{r_j=0\}`$ everywhere, and $`dr_j(V)>0`$ there at points of $`Y_K`$;
   - (b) $`V`$ is tangent to $`\pi^{-1}(\hat Z)`$ on $`\pi^{-1}(N_1')`$;
   - (c) $`(\partial C)^\sim\cap\operatorname{supp}V\subset\pi^{-1}(\operatorname{int}N_1)`$.

   *Construction.*
   - Cover the compact set $`Y_K\cap\pi^{-1}(N_2)`$ by finitely many local models of step 1 inside $`\pi^{-1}(N)`$
     whose coordinates have $`\hat Z=\{z_0=0\}`$ (or that miss $`\hat Z`$).
   - Cover the compact set $`Y_K\setminus\pi^{-1}(\operatorname{int}N_2)`$ by models disjoint from
     $`\pi^{-1}(N_1')`$.
   - In each model put $`V_\alpha=\sum_j\partial/\partial r_j`$ ($`\theta`$ and $`z''`$ fixed), averaged over $`G`$,
     which permutes the faces and preserves $`\hat Z`$.
   - Glue with a $`G`$-invariant partition of unity $`\{\rho_\alpha\}`$ with $`\sum\rho_\alpha=1`$ near $`Y_K`$,
     supported in a neighbourhood $`U_V`$ of $`Y_K`$ chosen so small that (c) holds. This is possible because
     $`(\partial C)^\sim\cap\partial\tilde X`$ is a compact subset of the open set $`\pi^{-1}(\operatorname{int}N_1)`$.
     So the compact set $`(\partial C)^\sim\setminus\pi^{-1}(\operatorname{int}N_1)`$ misses $`\partial\tilde X`$.

   Then:
   - (a) holds, because the face coordinate of another model is $`r_j'=|u|r_j`$, so $`dr_j'(V_\alpha)=|u|>0`$ on
     $`\{r_j=0\}`$, and a nonnegative combination keeps the inequalities;
   - (b) holds, because on $`\pi^{-1}(N_1')`$ only adapted models have $`\rho_\alpha\ne0`$, and their $`V_\alpha`$
     does not move $`z_0`$.

   *The flow.* Let $`\phi_t`$ be the flow of a smooth extension of $`V`$ across the faces, for $`t\in[0,t_0]`$.
   - It stays in $`\tilde X`$. In a local model, $`dr_j(V)\ge-Lr_j`$ ($`V`$ is Lipschitz), so along a trajectory
     $`r_j(t)\ge r_j(t_1)e^{-L(t-t_1)}`$ while it stays in the model (Grönwall). So the set of times at which the
     trajectory lies in $`\tilde X`$ is open as well as closed.
   - $`\phi_t(Y_K)\subset X`$ for $`t>0`$. At $`x\in Y_K`$, every face coordinate $`r_j`$ vanishing at $`x`$ has
     $`\dot r_j>0`$, so it is positive for small $`t>0`$, and the same bound keeps the trajectory off
     $`\partial\tilde X`$ afterwards. The others start positive.
   - For $`t\le t_0`$ small, points of $`\pi^{-1}(N_1)`$ stay in $`\pi^{-1}(N_1')`$ (bounded speed). For such a
     point $`x\in\pi^{-1}(\hat Z)`$, the set of $`t`$ with $`\phi_t(x)\in\pi^{-1}(\hat Z)`$ is closed. It is also
     open, by Grönwall in an adapted model, where $`V`$ is tangent to $`\{z_0=0\}`$, so $`|\dot z_0|\le L|z_0|`$. So
     the flow keeps $`\pi^{-1}(\hat Z)\cap\pi^{-1}(N_1)`$ in $`\pi^{-1}(\hat Z)`$.
   - $`\phi_t\to\mathrm{id}`$ in $`C^1`$ as $`t\to0`$, uniformly on compact sets.

   *Output.* For $`0<t\le t_0`$, $`\phi_t(S)\subset Z`$ for $`S=((\partial C)^\sim\cap\operatorname{supp}V)\cup A`$,
   and $`\phi_t`$ fixes the rest of $`(\partial C)^\sim`$, which lies in $`Z`$. So
   $`\phi_t((\partial C)^\sim+\zeta)\subset Z`$.
6. *Definition.* $`\operatorname{reg}_tC=\phi_t(C^\sim-\beta)`$, with the coefficients transported along
   $`s\mapsto\phi_s(x)`$, $`s\in[0,t]`$. It is a compact singular $`n`$-chain in $`X`$ with boundary
   $`\phi_t((\partial C)^\sim+\zeta)`$ in $`Z`$. Put $`\operatorname{reg}C=[\operatorname{reg}_tC]`$.
7. *Independence of the choices* (property 1).
   - *Of $`t`$.* For $`t'<t`$, the image of $`(C^\sim-\beta)\times[t',t]`$ under $`(x,s)\mapsto\phi_s(x)`$ is a
     compact $`(n+1)`$-chain in $`X`$. Its boundary is $`\pm(\operatorname{reg}_tC-\operatorname{reg}_{t'}C)`$ plus
     the image of $`((\partial C)^\sim+\zeta)\times[t',t]`$, which lies in $`Z`$.
   - *Of $`\beta`$, for fixed data.* If also $`b=\partial\beta'+\zeta'`$, then $`\beta-\beta'`$ is a relative cycle
     of $`(Y_K,A)`$. By Lemma RB1 in degree $`n`$, $`\beta-\beta'=\partial\gamma+\xi`$ with $`\xi`$ in $`A`$, and
     $`\phi_t(\beta-\beta')=\partial\phi_t(\gamma)+\phi_t(\xi)`$ with $`\phi_t(\xi)\subset Z`$.
   - *Of the triangulation.* Take a triangulation that refines both, with the subdivision chain map
     $`\mathrm{Sd}`$ and an acyclic-carrier chain homotopy $`H`$, $`H(\sigma)\subset\sigma`$, between the identity
     and $`\mathrm{Sd}`$ on singular chains. Then:
     - $`C^\sim-\mathrm{Sd}\,C^\sim=\partial HC^\sim+H(\partial C)^\sim+Hb`$;
     - $`\mathrm{Sd}\,b=\partial(\beta-Hb)+(\zeta-H\partial b)`$, with $`H\partial b`$ in $`A`$;
     - so $`\beta-Hb`$ serves for the refinement (by $`\beta`$-independence, any $`\beta`$ does, as a singular chain);
     - and $`(C^\sim-\beta)-(\mathrm{Sd}\,C^\sim-(\beta-Hb))=\partial HC^\sim+H(\partial C)^\sim`$.

     The last term is carried by $`(\partial C)^\sim`$, so $`\phi_t`$ maps it into $`Z`$.
   - *Of $`V`$ and the data $`(\bar W,N,N_1,N_1',N_2)`$.* Let data $`\mathcal D^1`$, $`\mathcal D^2`$ with fields
     $`V_1`$, $`V_2`$ and solutions $`\beta_1`$, $`\beta_2`$ be given. Build $`V_3`$ by step 5 for:
     - $`\bar W_3=\bar W_1\cup\bar W_2`$, which is admissible;
     - tangency on $`\pi^{-1}(N_1'^{\,1}\cup N_1'^{\,2})`$, inside $`N_2^1\cup N_2^2\subset N^1\cup N^2`$ (a union of
       open normal-crossings regions is one);
     - (c) for $`N_1^1\cap N_1^2`$.

     Then:
     - For $`i=1,2`$ and $`u\in[0,1]`$, $`(1-u)V_i+uV_3`$ has (a)–(c) for $`\mathcal D^i`$: it is inward on
       $`Y_K^i\subset Y_K^3`$, tangent on $`\pi^{-1}(N_1'^{\,i})`$, and (c) holds for $`N_1^i`$. The homotopy
       $`(u,x)\mapsto\phi^{(1-u)V_i+uV_3}_t(x)`$, for $`t`$ small uniformly in $`u`$, keeps the boundary in $`Z`$. So
       $`[\phi^{V_i}_t(C^\sim-\beta_i)]=[\phi^{V_3}_t(C^\sim-\beta_i)]`$.
     - With $`V_3`$ fixed, on a common refinement (previous bullet): $`\beta_1-\beta_2`$ is a relative cycle of
       $`(Y_K^3,A^{12})`$, with $`A^{12}=\pi^{-1}(\hat Z\cap D\cap\bar W_3\cap(N_1^1\cup N_1^2))`$. By Lemma RB1 it
       is $`\partial\gamma+\xi`$ with $`\xi`$ in $`A^{12}`$. Since $`N_1^i\subset\operatorname{int}N_1'^{\,i}`$,
       the flow of $`V_3`$ keeps $`A^{12}`$ in $`\pi^{-1}(\hat Z)`$ for small $`t`$, so $`\phi^{V_3}_t(\xi)\subset Z`$.
8. *The locally finite class* (property 2). Let $`\Phi(x,s)=\phi_s(x)`$ on $`(C^\sim-\beta)\times[0,t]`$. Then
   $`\Phi^{-1}(\partial\tilde X)=(|C^\sim-\beta|\cap\partial\tilde X)\times\{0\}`$, a subcomplex, and $`\Phi`$ is
   proper over $`X`$. So $`P=\Phi|_{\Phi^{-1}(X)}`$ is a locally finite $`(n+1)`$-chain in $`X`$. Its locally finite
   boundary is
   $`\operatorname{reg}_tC-(C^\sim-\beta)|_X-\Phi\big(((\partial C)^\sim+\zeta)\times(0,t]\big)`$. Here
   $`(C^\sim-\beta)|_X=C`$, because $`\beta\subset\partial\tilde X`$, and the last term lies in $`Z`$. So
   $`\operatorname{reg}_tC=C`$ in $`H^{\rm lf}_n(X,Z;\mathcal L)`$.
9. *Additivity and chains in $`Z`$* (property 3).
   - Additivity: use common admissible data. Take $`\bar W`$ a neighbourhood of both closures' intersections with $`D`$,
     meeting only non-resonant divisors, and $`N_1`$ a neighbourhood of both $`\overline{\partial C_i}\cap D`$ inside
     a normal-crossings region. Then closures and solutions $`\beta`$ add. By property 1 the classes do not depend on
     the data.
   - Chains in $`Z`$: if $`C\subset Z`$ and hypothesis 3 holds along $`\bar C\cap D`$, take $`N_1`$ a neighbourhood of
     $`\bar C\cap D`$, so that $`C^\sim\cap\partial\tilde X\subset A`$. Take $`\beta=0`$, $`\zeta=b`$, and (c) for
     $`C^\sim`$ in place of $`(\partial C)^\sim`$. Then $`\operatorname{reg}_tC=\phi_t(C^\sim)\subset Z`$, which is 0
     in $`H_n(X,Z;\mathcal L)`$.
   - Absolute cycles: an absolute $`\beta`$ is a relative one with $`\zeta=0`$, and by property 1 any relative choice
     gives the same relative class.
10. *Holomorphy* (property 4). Fix the data, with $`\bar W`$ meeting only $`\mathcal M`$, and fix $`V`$ and $`t`$
    for all $`s`$ at once.
    - Trivialise $`\mathcal L\otimes\mathcal L_s`$ on each cell of $`Y_K`$ by a basis at a nearby interior point,
      with a chosen branch of each $`\log f_i`$. The transport factors of the cellular complex of $`(Y_K,A)`$ are
      then $`\exp\big(\sum_is_i\,\Delta\log f_i\big)`$ times $`s`$-independent factors, so they are entire in $`s`$.
    - By naturality (Proposition D, hypothesis 1), the coefficients of $`C`$ are the branches of $`M_s`$ fixed by the
      same choice of $`\log f_i`$ on each simplex. So they are entire in $`s`$ (never meromorphic, unlike the
      $`c_\lambda`$), and so are those of $`C^\sim`$ and $`b(s)`$.
    - For $`s\notin\mathcal R`$, the exponents $`\lambda_j+\Delta\lambda_j(s)`$ of the divisors meeting $`\bar W`$
      (all in $`\mathcal M`$) are non-resonant, so the complex is exact (Lemma RB1). Its ranks are then fixed by the
      dimensions, from the top down, hence constant on $`\mathbb C^n\setminus\mathcal R`$.
    - Near each $`s_0\notin\mathcal R`$, a maximal minor of the degree-$`n`$ differential that does not vanish at
      $`s_0`$ gives, by Cramer's rule, a holomorphic $`\beta(s)`$ with $`b(s)-\partial\beta(s)`$ in $`A`$.
    - $`G(s)=\int_{\phi_t(C^\sim-\beta(s))}M_s\Omega`$ integrates, over fixed compact chains in $`X`$ (where
      $`M_s`$ has no poles), a form and coefficients that are holomorphic in $`s`$, locally uniformly on those chains.
      So $`G`$ is holomorphic near $`s_0`$.
    - By step 7 ($`\beta`$-independence at fixed data) it does not depend on the local choice, so these local
      functions are one holomorphic function on $`\mathbb C^n\setminus\mathcal R`$.
11. *The convergent case* (property 5).
    - Near a point of $`Y_K`$ over $`D_I`$, in the coordinates of step 1 on a cover,
      $`\Omega=\prod_{j\in I}f_j^{\lambda_j-1}H\,df_I\wedge dg`$ with $`H`$ holomorphic (Lemma W). Also
      $`f_j^{\lambda_j-1}df_j=r_j^{\lambda_j-1}e^{i\lambda_j\theta_j}(dr_j+ir_j\,d\theta_j)`$, and
      $`e^{i\lambda_j\theta_j}`$ is bounded on the local sheets where the branch is fixed.
    - Every coefficient of $`\pi^*\Omega`$ carries $`\prod_{j\in I}r_j^{\lambda_j-1}`$, whose modulus
      $`\prod r_j^{\operatorname{Re}\lambda_j-1}`$ tends to 0 wherever some $`r_j\to0`$, corners included. So
      $`\pi^*\Omega`$, with the branches fixed by the coefficients, extends to a continuous twisted form $`\omega`$ on
      a neighbourhood of $`Y_K`$ in $`\tilde X`$, equal to 0 on $`\partial\tilde X`$ there.
    - Compact subanalytic sets of dimension $`n`$ have finite $`n`$-volume (Yomdin and Comte, as in Proposition D,
      step 5), and $`C^\sim\cap\partial\tilde X`$ has dimension at most $`n-1`$. So $`\int_C|\Omega|<\infty`$.
    - Since $`\phi_t\to\mathrm{id}`$ in $`C^1`$, and $`\omega`$ is uniformly continuous on a compact neighbourhood of
      $`C^\sim\cup\beta`$:
      - $`\int_{\phi_t(C^\sim)}\Omega=\int_{C^\sim}\phi_t^*\omega\to\int_{C^\sim}\omega=\int_C\Omega`$;
      - $`\int_{\phi_t(\beta)}\Omega=\int_\beta\phi_t^*\omega\to\int_\beta\omega=0`$, with $`\beta`$ simplicial.
    - The period of $`\operatorname{reg}_tC`$ does not depend on $`t`$ (step 7), so it equals the limit,
      $`\int_C\Omega`$. $`\blacksquare`$

*Remarks.*
- Lemma RB1 is where non-resonance enters, through the fibres of $`\partial\tilde X\to D`$ only. It is the
  computation behind Lemma C's vanishing of the stalks of $`Rj_*\mathcal L`$, since $`Rj_*=R\pi_*\circ R\iota_*`$
  for $`X\overset{\iota}{\hookrightarrow}\tilde X\overset{\pi}{\to}\bar X^\infty`$. The absolute construction is
  standard. The relative version, with $`\hat Z`$ transverse to $`D`$, is proved here.
- Lemma W's circle actions are replaced by one inward vector field, which needs no compatibility between charts: a
  convex combination of inward vectors is inward. Lemma W's torus terms are replaced by the single term
  $`\int_{\phi_t(\beta)}\Omega`$, which tends to 0 when the exponents exceed 1.
- Nothing else about Lemma W is used or changed. The earlier route (Proposition W and its face table) still uses
  Lemma W's explicit chain.

**Proposition D′ (Proposition D with the regularisation of Proposition RB).** Assume hypotheses 1–3 and 5 of
Proposition D, and hypotheses 1 and 3 of Proposition RB in place of Proposition D's hypothesis 4 (normal crossings of
$`D`$ near $`\bar C\cap D`$, and of $`\hat Z`$ and the divisors at the points of $`\overline{\partial C}\cap D`$; no
circle actions). Then $`\langle\operatorname{reg}C,\Omega\rangle=\int_C\Omega`$, with $`\operatorname{reg}C`$ the
class of Proposition RB.

*Proof.* Steps 2 and 3 of Proposition D are unchanged: $`F(s)=\int_CM_s\Omega`$ is holomorphic on $`U`$ and
continuous on bounded subsets of $`\bar U`$. By Proposition RB, property 4 (with $`\bar W`$ meeting only
$`\mathcal M`$), $`G(s)`$ is holomorphic on $`\mathbb C^n\setminus\mathcal R`$.

Take $`s\notin\mathcal R`$ with $`\operatorname{Re}(\lambda_j+\Delta\lambda_j(s))>1`$ for every $`D_j\in\mathcal M`$. Such
$`s`$ form an open set: $`cs^*`$ plus a small ball, for $`c`$ large, minus $`\mathcal R`$. For them, property 5 applied
to $`M_s\Omega`$ gives $`G(s)=F(s)`$. The poles of $`M_s`$ on divisors outside $`\mathcal M`$ do not enter, because
$`\bar W`$ misses them.

Steps 6 and 7 of Proposition D then give $`G=F`$ on $`U\setminus\mathcal R`$ and $`G(0)=F(0)`$. $`\blacksquare`$

*Checks of Proposition RB* (run 38; criteria fixed before the run, failures kept;
`geocusp.blowup_regularisation` and `tests/test_blowup_regularisation.py` repeat them). The recipe of steps 1–6, run
literally on two examples, with $`\beta`$ found from the cellular boundary with transport factors:
- *RB-1.* $`X=\mathbb C\setminus\{0,1\}`$, $`\Omega=x^{a-1}(1-x)^{b-1}dx`$, $`C=(0,1)`$. The period of the pushed
  chain equals $`\Gamma(a)\Gamma(b)/\Gamma(a+b)`$ to $`10^{-9}`$ at three points with negative exponents and two
  $`\varepsilon`$: 6 of 6, errors at most $`5\cdot10^{-13}`$. At $`a=1`$ (trivial monodromy) $`\partial\beta=b`$ has
  no solution, as it must (relative residual 0.29).
- *RB-2a.* $`C=\{x,y>0,\ x+y<\tfrac12\}`$, $`\hat Z=\{x+y=\tfrac12\}`$. The relative twisted homology of the boundary
  skeleton (two cylinders and the corner torus, relative to the circles over the points of $`\hat Z`$) vanishes in
  every degree at three points (Lemma RB1). At $`a=1`$ it is $`(0,1,1)`$: detected, as it must be.
- *RB-2b.* The relative period of the pushed chain equals $`B(a,b)\,B_{1/2}(a+b,c)`$, the analytic continuation, to
  $`10^{-7}`$ at three points and two $`\varepsilon`$: 6 of 6, errors $`2\cdot10^{-10}`$ to $`8\cdot10^{-9}`$.
- Before the first run the step of the numerical Jacobians was changed from $`10^{-12}`$ to $`10^{-7}`$ and
  Gauss–Legendre quadrature was switched on; no result had been seen. Not tested numerically: orbifold quotients,
  points of $`A`$ where $`\hat Z`$ meets several divisors, the independence of the data, the holomorphy in $`s`$.
- *Internal review* (two rounds, local). The first found two gaps, both fixed: the comparison of two sets of data
  (now through a third field, step 7), and the choice of $`\bar W`$, which broke additivity for $`K_1+K_2`$ (now
  $`\bar W`$ meets only non-resonant divisors). The second confirmed the fixes and the continuation in $`p`$.

**Lemma B (the ends of $`K`$'s first edge piece).** Spacelike diagonals, $`0<\eta<\tfrac12`$, $`T>0`$. Let $`K_1`$
be $`K`$ restricted to $`0<\beta<1`$, over real base points $`(\beta,\kappa,\nu,m)`$ with $`m>0`$, with the
keyholes of Lemma S′ fixed as follows:
- the circle $`|\alpha-\alpha_3|=r_b`$ with $`r_b=D_b/2`$ (so $`\theta_1=\theta_2=\tfrac12`$);
- the lips of the real ray $`\alpha\ge\alpha_3+r_b`$.

$`K_1`$ is then semialgebraic, hence globally subanalytic in $`\bar X^\infty`$. The bounds below hold as
written for any $`r_b\in[\theta_1D_b,(1-\theta_2)D_b]`$, and for any ray in $`\{\operatorname{Re}(\alpha-\alpha_3)\ge0,\ \operatorname{Im}(\alpha-\alpha_3)\ge0\}`$
or its mirror.

Then:
1. $`\bar K_1`$ meets the boundary of $`\bar X^\infty`$ only in $`Y`$, $`E_\infty`$, $`\hat I`$, $`T_3`$,
   $`E_{12}`$, $`E_{x_2}`$, $`E_{x_3}`$, $`E_{23}`$ and $`E_{34}`$. In particular it meets none of $`\hat T_1`$,
   $`\hat T_2`$, $`\hat T_4`$, $`\hat T_\infty`$, $`E_{14}`$, $`E_{x_1}`$, $`E_{x_4}`$.
2. The closure of $`\partial K_1`$ (the slice $`\beta=0^+`$) meets only:
   - $`Y`$;
   - $`E_\infty`$;
   - $`\hat I`$, at points of $`\hat Z`$;
   - $`E_{12}`$, along $`L_{12}`$ at finite $`\alpha\notin\{0,-1\}`$ and at $`P_0`$;
   - $`E_{34}`$, over the point where $`L_{34}`$ crosses $`\beta=0`$.
3. Every boundary point of $`\bar K_1`$ has real type: the base is real and only $`\alpha`$ is complex.

The second piece is the first piece of the square relabelled by Lemma O. Its list is the mirror one: $`Y`$,
$`E_\infty`$, $`\hat I`$, $`T_4`$, $`E_{12}`$, $`E_{x_1}`$, $`E_{x_4}`$, $`E_{14}`$, $`E_{34}`$.

*Proof.* Write $`X_k=a_k(\alpha-\alpha_k)`$, with $`a=(-\beta,-\beta,1-\beta,-(\beta+T))`$. Write
$`Q_{34}=(\kappa-\kappa_*)^2+\nu^2+m^2`$, with $`\kappa_*=C(1-\beta)/(1+T)`$. The following identities are exact
(D11):

```math
\alpha_3-\alpha_2=\frac{\rho}{\beta(1-\beta)},\qquad \alpha_3-\alpha_1=\alpha_3-\alpha_2+1,\qquad
\alpha_3-\alpha_4=\frac{(1+T)\,Q_{34}}{(1-\beta)(\beta+T)} .
```

So at real base points $`\alpha_3`$ is the largest zero, and $`D_b=\min(\alpha_3-\alpha_2,\alpha_3-\alpha_4)`$.
$`D_b`$ vanishes only on the projections of the edges $`(2,3)`$ ($`\rho=0`$) and $`(3,4)`$ ($`Q_{34}=0`$), both in
$`\{m=0\}`$: Theorem L's strict separation for $`m>0`$.

1. *Lower bounds on $`K_1`$.* For $`k\ne3`$:
   - on the circle, $`|\alpha-\alpha_k|\ge(\alpha_3-\alpha_k)-r_b\ge\theta_2(\alpha_3-\alpha_k)`$;
   - on the lips, $`|\alpha-\alpha_k|\ge\operatorname{Re}(\alpha-\alpha_k)\ge\alpha_3-\alpha_k`$.

   So $`|X_k|\ge\theta_2|X_k(\alpha_3)|`$, with

   ```math
   |X_1(\alpha_3)|=\beta+\frac{\rho}{1-\beta},\qquad|X_2(\alpha_3)|=\frac{\rho}{1-\beta},\qquad
   |X_4(\alpha_3)|=\frac{(1+T)\,Q_{34}}{1-\beta} .
   ```

   Also $`|X_3|\ge\theta_1(1-\beta)D_b`$ on $`K_1`$, and $`|\alpha-\alpha_3|\le D_b`$ on the circle.
   Consequences:
   - $`|X_2|\ge c\,(\beta|\alpha|+\rho)`$ on $`K_1`$, with $`c=\min(\theta_2/2,1/\sqrt2)`$:
     - on the circle, $`\beta|\alpha|\le\beta(\alpha_3+D_b)\le\rho(1+\beta)/(1-\beta)`$;
     - on the lips, $`\beta\alpha`$ and $`\rho`$ lie in the closed first quadrant.
   - $`|X_4|\ge c'\,(|b|+Q_{34})`$ on $`K_1`$, where $`b=X_3-X_4=(1+T)(\alpha-\alpha_3)+(\beta+T)(\alpha_3-\alpha_4)`$
     (D11):
     - on the circle, $`|b|\le(2+2T)D_b\le C\,Q_{34}/(1-\beta)`$;
     - on the lips, $`\alpha-\alpha_3`$ and $`\alpha_3-\alpha_4`$ lie in the closed first quadrant, so
       $`|X_4|=(\beta+T)|(\alpha-\alpha_3)+(\alpha_3-\alpha_4)|\ge c|b|`$.
   - Near $`x_2`$ one has $`D_b=\alpha_3-\alpha_2`$. If instead $`D_b=\alpha_3-\alpha_4`$, then
     $`D_b\to1`$ as $`\beta,\rho\to0`$, and $`|\alpha|\ge\theta_1D_b-\alpha_3`$ stays bounded below.
     Hence $`|\alpha|\ge\theta_1D_b-\alpha_3\ge\tfrac12\theta_1\rho/\beta`$ near $`x_2`$ once $`\beta\le\theta_1/2`$.
     In general $`|\alpha|\ge c\min(\rho/\beta,1)`$.
2. *The divisors that can be reached.* $`X_1`$, $`X_2`$, $`X_4`$ tend to 0 on $`K_1`$ only where their values at
   $`\alpha_3`$ do:
   - near $`L_{12}`$ and at $`x_1`$, $`x_2`$ ($`\beta\to0`$ and $`\rho\to0`$);
   - on the edge $`(2,3)`$ ($`\rho\to0`$);
   - on the edge $`(3,4)`$ ($`Q_{34}\to0`$).

   $`X_3`$ tends to 0 where $`D_b`$ or $`1-\beta`$ does. In each region, the strict transform of $`T_k`$
   ($`k=1,2,4`$) is $`X_k`$ divided by the local monomial of the exceptional divisors, and the bounds of item 1
   keep it away from 0:

   | Region of $`\bar K_1`$ | Local monomial | Bound used |
   | --- | --- | --- |
   | $`E_{34}`$, $`0\le\beta\le1-\delta`$ (D10's charts) | $`N^2\asymp\lvert b\rvert+Q_{34}`$, for $`X_3`$ and $`X_4`$ | $`\lvert X_4\rvert\ge c'(\lvert b\rvert+Q_{34})`$ |
   | $`E_{23}`$, $`\beta\in[\delta,1-\delta]`$ | $`\lvert\alpha\rvert+\rho`$, for $`X_2`$ and $`X_3`$ | $`\lvert X_2\rvert\ge c(\beta\lvert\alpha\rvert+\rho)`$ |
   | $`E_{x_2}`$, generic, and its corners with $`E_{12}`$ and $`E_{23}`$ | $`X_2`$: $`\beta\lvert\alpha\rvert+\rho`$ in all three regions (corner charts: D11 for $`E_{23}`$, the same algebra for $`E_{12}`$). $`X_1`$: $`\beta+\rho/\lvert\alpha\rvert`$ at the $`E_{12}`$ corner, $`\beta`$ at the $`E_{23}`$ corner, $`t`$ at the generic point | $`\lvert X_2\rvert\ge c(\beta\lvert\alpha\rvert+\rho)`$; $`\lvert X_1\rvert\ge\theta_2\beta`$ and $`\rho/\lvert\alpha\rvert\le2\beta/\theta_1`$ (item 1) |
   | $`E_{x_3}`$, $`t\asymp\lvert\alpha\rvert+(1-\beta)+\sqrt\rho`$, and its corners with $`E_{23}`$ and $`E_{34}`$ | $`X_4`$: $`t`$, and $`t\tau_{34}^2\asymp(\lvert b\rvert+Q_{34})/t`$ at the $`E_{34}`$ corner. $`X_2`$: $`t`$, and $`\lvert\alpha\rvert+\rho/(1-\beta)`$ at the $`E_{23}`$ corner | $`\lvert X_4\rvert\ge c'(\lvert b\rvert+Q_{34})`$ and $`\ge\theta_2(1+T)Q_{34}/(1-\beta)`$. At the generic point of $`E_{x_3}`$, either $`\lvert b\rvert\asymp t`$ or $`Q_{34}\asymp t^2`$ with $`1-\beta\lesssim t`$, so $`\lvert X_4\rvert\gtrsim t`$. $`\lvert X_2\rvert\ge c\max(\lvert\alpha\rvert,\rho/(1-\beta))`$ |
   | $`E_{12}`$ along $`L_{12}`$ (finite $`\alpha`$, $`\lvert\alpha\rvert`$ and $`\lvert\alpha+1\rvert`$ bounded below) | $`N^2\asymp\lvert B\rvert+\rho`$, $`B=-X_2/\alpha`$ | $`\lvert B\rvert\ge\theta_2\rho/\lvert\alpha\rvert`$; $`\lvert X_1\rvert\ge\theta_2(\beta+\rho)\gtrsim N^2`$ |
   | $`E_\infty`$, generic $`B`$ | — | $`\lvert B\rvert=\lvert X_2\rvert/\lvert\alpha\rvert\ge\theta_2\beta/(1+\beta)`$ on circles and $`\ge\beta`$ on lips. $`\lvert B+T\rvert\ge T`$ on lips. On circles at large $`\rho`$, $`B+T=(-X_4+T\beta-T+2\kappa C)/\alpha`$ with $`\lvert X_4\rvert\ge\theta_2(1+T)Q_{34}/(1-\beta)`$ and $`Q_{34}\asymp\rho\gtrsim\lvert\alpha\rvert`$; where $`\lvert\alpha\rvert\ll\rho`$, $`\lvert B\rvert`$ is large (the $`\hat I`$ region) |
   | $`P_0=E_{12}\cap E_\infty`$ ($`\beta\to0`$) | D5's $`P`$ charts | The chain lands at $`N=M=0`$ with $`\lvert v_2\rvert^2=\rho/\lvert X_2\rvert\le(1-\beta)/\theta_2`$. There $`\hat T_1\to-1`$ and the $`X_4`$ factor is a unit |
   | $`\hat T_\infty`$ | — | not met: at real type $`\beta`$ has a pole there (D7), and $`\beta\in(0,1)`$ |
   | $`\hat I`$ | the charts where $`\beta=-b/(L\cdot\text{unit})`$ | bounded $`\beta`$ reaches $`\hat I`$ only on $`\hat Z`$; in the other charts the numerator is a unit and $`\hat I`$ is not reached |
   | $`E_{14}`$ and $`L_{14}`$ | — | $`L_{14}`$ crosses $`0<\beta<1`$ (at $`m=0`$), but on $`K_1`$, $`\lvert X_1\rvert\ge\theta_2(\beta+\rho/(1-\beta))>0`$, and $`Q_{34}>0`$ on $`L_{14}`$. So neither $`X_1`$ nor $`X_4`$ tends to 0 there |

   The cusps $`x_1`$ and $`x_4`$ lie in $`\beta\le0`$. Near $`\beta=0`$, the bounds keep $`|\alpha+1|`$ and
   $`D_b`$ bounded below ($`\alpha_4\to-1`$, $`D_b\to1`$).
3. *The slice $`\beta=0^+`$.*
   - $`\alpha_1,\alpha_2\to-\infty`$, and $`D_b=\alpha_3-\alpha_4`$.
   - As $`\rho\to0`$, $`D_b\to1`$, so the circle keeps $`|\alpha|`$ and $`|\alpha+1|`$ bounded below: the slice
     keeps away from the cusps.
   - It pinches only at $`Q_{34}=0`$, the crossing with $`L_{34}`$.
   - It reaches infinity at $`B=\rho/\alpha`$: at $`P_0`$, at generic $`B`$, and on $`\hat I`$ (when the circle
     passes near $`\alpha=0`$ at large $`\rho`$).

   This gives part 2. $`\blacksquare`$

**Corollary D (tameness of $`K+F_0`$, without the face table).** Spacelike diagonals, $`0<\eta<\tfrac12`$, $`T>0`$,
the weight $`z^p`$ with $`p\notin\mathbb Z`$ and $`|\operatorname{Re}p|<\min(\eta,\tfrac12-\eta)`$ (Lemma S′'s
range), and $`K`$ with the keyholes of Lemma B. Then, with $`\operatorname{reg}`$ the class of Proposition RB,

```math
\langle\operatorname{reg}(K+F_0),\Omega\rangle=\int_K\Omega .
```

*Proof.*
1. *Proposition RB applies to $`K_1`$, $`K_2`$ and $`F_0`$, with the same $`\hat Z`$.*
   - *Subanalytic pieces.* $`K_1`$ is semialgebraic (Lemma B), and $`K_2`$ is its image under Lemma O. $`F_0`$ is
     semialgebraic too: $`F_0=H\times(D_{0+}-D_{0-})`$ over $`\{\beta=0\}`$, with the keyholes of Lemma B, of radius
     $`r_b=D_b/2`$, where $`D_b`$ is a minimum of semialgebraic functions.
   - *Normal crossings of the boundary* near the closures: Lemma C away from $`E_\infty`$, and D5 on $`E_\infty`$
     (generic, at $`P_0`$ and at $`I`$), in the coordinates of the smooth orbifold covers.
   - *Normal crossings with $`\hat Z`$.* The closures of $`\partial K_1`$, $`\partial K_2`$ and $`F_0`$ meet the
     boundary only at points where $`\hat Z`$ and the divisors through them have normal crossings:
     - $`\partial K_i`$: Lemma B, part 2.
     - $`F_0`$: Proposition W′, part 1, lists its ends, and no face meets the strict transforms of $`T_1`$, $`T_2`$,
       $`T_4`$; this lifts to $`\bar X^\infty`$. $`\bar F_0`$ keeps away from the cusps (discs of radius at least
       $`\theta_1`$ about $`\alpha_3\to0`$ and $`\alpha_4\to-1`$ are removed), from $`\hat T_\infty`$ (by real type,
       $`1+d_1^2+u_1^2\ge1`$) and from $`B=-T`$ (the disc about $`\alpha_4`$ is removed).
       It also meets $`E_{34}`$, where $`L_{34}`$ crosses $`\beta=0`$ (see "What it does not settle").
     - Normal crossings there: D5 at $`E_\infty`$, $`E_{12}`$, $`\hat I`$ and $`Y`$ (D5's factors include $`m`$);
       D10 at $`E_{34}`$.
     - For every $`T>0`$: D13 (the arrangement without $`X_4`$, which does not involve $`T`$, has its bad locus on
       $`\hat T_1\cap\hat T_2`$ or at $`\alpha\in\{0,-1\}`$), together with the form of $`E_{34}`$ for general $`T`$:
       $`X_3=(1-\beta)\tilde b-Q`$, $`X_4=-(T+\beta)\tilde b-Q`$ with $`\tilde b=b/(1+T)`$.
   - *The same $`\hat Z`$.* Lemma O gives $`\beta'=-\beta/T`$, so it maps $`\hat Z`$ to itself, and
     $`\partial K_2\subset Z`$.
   - *Non-resonance.* With $`p\notin\mathbb Z`$ every divisor is non-resonant (Lemma C, and
     $`\lambda(E_\infty)=4-2\eta`$), so common data for the three chains are admissible.

   By property 3, $`\operatorname{reg}(K+F_0)=\operatorname{reg}K_1+\operatorname{reg}K_2`$ in
   $`H_5(X,Z;\mathcal L)`$, and $`\operatorname{reg}F_0=0`$, since $`F_0`$ lies in $`Z`$.
2. Proposition D′ applies to $`K_1`$ with $`M_s=X_1^{s_1}X_2^{s_2}X_3^{s_3}X_4^{s_4}m^{s_m}`$:
   - $`K_1`$ is natural in the local system (Theorem L), globally subanalytic (Lemma B), and has
     $`\partial K_1\subset Z`$;
   - it is absolutely integrable (Lemma S′);
   - its met divisors (Lemma B) have $`\lambda\in\{2\eta,4-2\eta,-p\}`$, none an integer;
   - $`s^*=(-3,0,4,-7,8)`$ raises them all by at least 2 (D9).
   - the normal crossings are those of step 1.

   The poles of $`M_{s^*}`$ lie only on divisors that $`\bar K_1`$ does not meet: $`\hat T_1`$, $`\hat T_4`$,
   $`\hat T_\infty`$, $`E_{x_1}`$, $`E_{x_4}`$, $`E_{14}`$.
   With $`\bar W`$ chosen to meet only the divisors that $`\bar K_1`$ meets,
   $`\langle\operatorname{reg}K_1,\Omega\rangle=\int_{K_1}\Omega`$. By property 1 this is the class in step 1's sum.
3. The second piece follows by Lemma O, with $`s^{*\prime}=(0,-3,-7,4,8)`$ and $`\lambda(T_4)=p`$. Summing the two
   pieces gives the identity in $`H_5(X,Z;\mathcal L)`$. $`K+F_0`$ is an absolute cycle ($`\partial K=-\partial F_0`$).
   By property 2 and Lemma C its absolute class is the unique regularisation of Theorem L's class, and by property 3
   it maps to the relative one, whose period is the same, since $`\Omega`$ restricts to 0 on $`Z`$. $`\blacksquare`$

*What it settles.*
- The tameness of $`K`$ on Lemma S′'s range ($`p\ne0`$), which the status list gave as "reduced by Lemma P to that
  of $`\tilde R`$".
  - It needs neither that reduction, nor Proposition W′'s table (six rows argued), nor Proposition W's torus
    estimates, nor Lemma W's circle actions: the regularising cycle is Proposition RB's.
  - Nothing in it needs a torus term to be small on its own.
- With Lemma P's decomposition and Proposition F's region-by-region identity
  ($`\int_K\Omega=\int_{K'}\Omega=\sum_cP(\tilde A_c)+\int_{\tilde R}\Omega`$ on Lemma S′'s range), the period of
  $`\operatorname{reg}\tilde R`$ is $`\int_{\tilde R}\Omega`$ there. So $`\tilde R`$ is tame as a sum, again
  without the face table. The existing corollary's continuation in $`p`$ then applies, through Proposition RB,
  property 4.

*What it does not settle.*
- That the charts of D5, D10 and D13 cover every point that step 1 needs is as in run 34; Proposition RB adds no
  check of its own. The earlier route (Proposition W and its face table) still uses Lemma W's explicit chain.
- Lemma B is proved by inequalities and exact identities. The numerical checks are consistency checks:
  - D12 sampled $`E_{34}`$, $`E_{23}`$ and $`E_\infty`$.
  - The internal review sampled the corners at $`x_2`$ and $`x_3`$ (R3), and $`E_{12}`$, $`P_0`$, $`x_1`$ (R5).
  - The registered corner test R3 failed its ratio rule on 3 of 18 entries at $`T=1.7`$ and 2 of 18 at $`T'`$,
    with every minimum at least 0.0063. A post hoc rerun in the weighted charts (R3b) passes 18 of 18 and 17 of 18,
    the last a tail event with no trend.
- Weights other than $`z^p`$; the class identity of condition 2 itself; Lemma P's hypotheses at complex base points
  away from the admissible set (Lemmas Q, Q′ and Q″ are stated there).
- Proposition W′'s list of $`F_0`$'s ends omits $`E_{34}`$. $`L_{34}`$ crosses $`\beta=0`$ at
  $`\kappa=C/(1+T)`$, $`\nu=m=0`$, where both keyholes shrink, so $`\bar F_0`$ meets $`E_{34}`$ there.
  - Its strict-transform statement is still right: the removed discs keep $`|X_3|,|X_4|\gtrsim N^2`$.
  - Corollary D is unaffected ($`F_0\subset Z`$, D10). W′'s count for $`F_0`$ has no $`E_{34}`$ row.

*Checks* (run 34; criteria fixed before each run, failures kept;
`geocusp.chain_tameness` and `tests/test_chain_tameness.py` repeat the exact
ones).
- *D1, D6, D7 (sympy, exact).*
  - The orders of $`X_1,\dots,X_4`$ and $`m`$ along each divisor, at $`T=1.7`$
    and at $`T'=10/17`$ (the second piece, by Lemma O), were as registered.
  - Along $`E_\infty`$, in all twelve charts that contain it: $`X_i`$ order
    $`-2`$, $`m`$ order $`-1`$, Jacobian order $`-6`$.
  - $`\beta`$ is regular at the real-type points of $`E_\infty`$ away from
    $`\hat I`$ and $`\hat T_\infty`$.
- *D5 (Singular, exact).* The locus where $`\hat Z`$ and the boundary fail to
  cross normally, in 26 charts of $`\bar X^\infty`$: three controls in
  $`\bar X`$, $`E_\infty`$ generic, at $`P_0`$ and at $`I`$, $`E_{12}`$ near
  $`P_0`$ and along $`L_{12}`$.
  - The method: for every subset of the factors, the subset together with its
    maximal Jacobian minors; the union of these loci; its minimal associated
    primes; and the factors that contain each. A failure of normal crossings
    can only add components, so the test is conservative.
  - The registered rule passed at $`T=1.7`$ and $`T'`$, with a deviation. 23
    components lie on the finite edges $`(3,4)`$ and $`(4,1)`$ and on $`T_4`$ with
    $`T_1`$ or $`T_3`$ and $`Y`$. $`\hat Z`$ is not involved in any of them, and
    Lemma C blows those edges up.
  - The three controls fail, as they must: $`\bar Z`$ is tangent to
    $`T_\infty`$ along $`C_\infty`$.
  - A classification added after the run: each of the 47 components lies on
    the strict transform of $`T_1`$, $`T_2`$ or $`T_4`$. Eight of them are
    artefacts of the $`F`$ charts at $`\alpha=0`$, which are not charts of
    $`\bar X^\infty`$ there (the internal review). So there are 39 genuine
    components and 8 artefacts.
- *D13 (Singular, exact; registered after the internal review).* The same 26
  charts without $`X_4`$. Then no factor involves $`T`$, so the result holds for
  every $`T>0`$. Pass: each bad component lies on both $`\hat T_1`$ and
  $`\hat T_2`$, or at $`\alpha\in\{0,-1\}`$ of an $`F`$ chart.
  - It passed: 14 components on $`\hat T_1\cap\hat T_2`$, and 4 at
    $`\alpha=0`$.
  - The three controls fail, as they must.
- *D10 (Singular, exact).* The weighted blow-up of the edge $`(3,4)`$ over
  the point where it crosses $`\beta=0`$, in the coordinates
  $`(\beta,\,b=X_3-X_4,\,\kappa-C(1-\beta)/(1+T),\,\nu,\,m)`$.
  - No bad component of the four blown-up charts meets $`E_{34}`$ over
    $`\beta=0`$. The unblown control contains the crossing point, as it must.
  - It passed at $`T=1.7`$ and $`T'`$, and at $`T=1`$ and 5 (rerun by the
    internal review, and by the module).
  - The closed forms of $`X_3`$ and $`X_4`$ in these coordinates are exact.
- *D8 (exact linear programme)* used three exponents, $`(X_3,X_4,m)`$, on
  $`\tilde R`$. It passed as registered, but it does not apply. $`\tilde R`$ is
  not natural in the local system (Proposition D, remarks). Moreover the rows
  of $`E_\infty`$ and $`E_{34}`$ are opposite on $`(X_3,X_4,m)`$, so no such
  deformation exists for $`K`$.
- *D9 (exact linear programme).* Five exponents. $`s^*=(-3,0,4,-7,8)`$ raises
  $`(Y,E_\infty,\hat I,T_3,E_{12},E_{x_2},E_{x_3},E_{23},E_{34})`$ by
  $`(8,4,4,4,2,9,9,16,2)`$. The mirror $`s^{*\prime}=(0,-3,-7,4,8)`$ does the
  same for the second piece.
  - With $`\hat T_1`$ and $`\hat T_2`$ added to the met list the programme is
    infeasible: $`\hat I+E_{34}+2\hat T_1+2\hat T_2=0`$. So Lemma B's
    avoidance of them is needed.
  - The internal review recomputed all the orders at $`T=1.7`$ and 3 with its
    own code, and they agreed.
- *D11 (sympy, exact).* The identities of Lemma B and of the corner charts at
  $`x_2`$ hold symbolically in $`T`$.
  - The first run failed on a malformed check line; it was rerun with that line
    removed.
  - Its registered rule also named the lower bounds on the keyhole, which it
    did not test. The bounds are sampled below.
- *D12 (consistency check).* 50 digits, 500 points per shell, scales
  $`10^{-2}`$ to $`10^{-8}`$, at $`E_{34}`$, $`E_{23}`$ and $`E_\infty`$ (with
  $`\beta\in[0.1,0.9]`$ there). Every strict-transform function stays bounded
  below:
  - $`|X_4|/N^2`$: 0.67 to 0.69 at $`E_{34}`$;
  - $`|X_2|/N^2`$: 0.11 to 0.15 at $`E_{23}`$;
  - $`|B|`$, $`|B+T|`$: 0.10 to 0.12 and 1.80 to 1.82 at $`E_\infty`$.

  The control near $`L_3`$ decays, as it must.
- *The internal review, with its own code and registered criteria.*
  - R2: Lemma B's inequalities, on 20 000 keyhole points at 40 digits. They
    hold, apart from the first draft's bound near $`x_2`$ (see the record).
  - R5 passed at both $`T`$: $`E_{12}`$ at finite $`\alpha`$, $`P_0`$, and the
    distance from $`x_1`$.
  - R6 passed: $`K_1`$ at the crossing of $`L_{34}`$ with $`\beta=0`$.
  - R3, the corners at $`x_2`$ and $`x_3`$, **failed its ratio rule**: on 3 of 18
    entries at $`T=1.7`$ (ratios 0.48, 0.40, 0.446), and on 2 of 18 at $`T'`$.
    - Every shell minimum was at least 0.0063. Both controls failed, as they
      must.
    - Its diagnosis, made after the failure: the dips come from evaluating the
      generic-chart formula just outside the corner threshold. There the value
      is the corner strict transform times $`N^2`$, not a decay.
    - A rerun after the failure, in the weighted charts throughout, down to
      $`10^{-12}`$: it passed 18 of 18 at $`T=1.7`$, with minima at least 0.080.
      At $`T'`$ it passed 17 of 18; the last, $`\hat T_4`$ on the long lips at
      $`x_3`$, had minima 0.078 to 0.27 with no trend.
- *In the repository*, `chain_tameness.keyhole_bounds` samples the bounds of
  Lemma B, item 1, with $`r_b=D_b/2`$ and the real ray, at $`T=1.7`$ and
  $`10/17`$. The smallest ratios are:
  - 1 for $`X_2`$, $`X_3`$, $`X_4`$ (equality, at the point facing the nearest
    zero);
  - $`1+10^{-6}`$ for $`X_1`$;
  - $`4/3`$ for the monomial bound on $`X_2`$.

*Record.*
- *The route first registered fails.* Run 34 was registered to prove the six
  rows of W′ that are argued, by two lemmas on J2 faces and on polar
  integrability. Before any computation, it also recorded that a deformation of
  the exponents was infeasible on $`\bar X`$. The exact programme confirmed this
  (certificate $`2T_3+2T_4+E_{12}+I=0`$).
  - Proposition D was then registered for one edge piece at a time.
  - The two lemmas' tests were not run, and the lemmas are not claimed.
- *D must be applied to $`K`$.* The first application was to $`\tilde R`$
  (D8). $`\tilde R`$'s factors $`c_\lambda`$ make it a cycle only for its own
  exponents, so the deformed identity fails.
  - The switch to $`K`$ brought in $`E_{34}`$ (the keyhole pinches at the edge
    $`(3,4)`$), $`E_{x_2}`$ and $`E_{23}`$. It needed five exponents.
  - It was registered before D9 to D12 were computed.
- *Corrections made before the review.*
  - The first list said that $`\bar K_1`$ avoids $`\hat I`$. Bounded $`\beta`$
    reaches $`\hat I`$ on $`\hat Z`$. $`\hat I`$ is in the list now, and the
    programme is unchanged, since $`\hat I`$ has $`E_\infty`$'s row.
  - D5's parser read a variable as sympy's function $`N`$. It was fixed before
    the classification was read.
  - One component at $`P_0`$ fitted no registered category: it passes through
    $`x_1`$, off $`E_\infty`$. A category for it was added after the output.
- *The internal review corrected the first draft of this section.* The draft:
  - had a false bound near $`x_2`$. As written it fails where
    $`D_b=\alpha_3-\alpha_4`$ (290 of 427 such points), and it holds near
    $`x_2`$, where $`D_b=\alpha_3-\alpha_2`$;
  - said that the edge $`(1,4)`$ lies in $`\beta\le0`$. $`L_{14}`$ crosses
    $`0<\beta<1`$. $`E_{14}`$ is still not met, by the bounds on $`X_1`$ and
    $`Q_{34}`$;
  - gave a two-sided estimate of $`X_4`$ at $`E_{x_3}`$ that fails along the
    weight-2 direction. The lips' bound and a case analysis replace it;
  - did not state, in step 1, which homology vanishes, or the excision near
    the closure of $`\partial C`$;
  - did not state, in step 5, the subanalyticity of the family and the
    exceptional radii;
  - left the keyholes' radii and rays free, so the chain was not fixed as a
    semialgebraic set;
  - cited Lemma B for $`F_0`$'s ends, which are Proposition W′'s, part 1;
  - claimed every $`T>0`$ on runs at two values of $`T`$. D13 was registered
    for this;
  - said that the torus terms tend to 0, where only their weighted sum does.

  It also found that `d10check` printed its control without testing it. It now
  tests it.
- *The module's first run* failed one of its twelve identities. The check had
  the wrong sign: $`X_4(\alpha_3)=-(1+T)Q_{34}/(1-\beta)`$, and only its modulus
  is used.

**How the null lines meet the cusp resolutions** (`line_junctions`).

- *$`L_3`$ at $`x_3`$.* In the weighted chart of $`(Z_2,Z_3,Z_4,Z_1)`$, the
  points $`x_3+\lambda p_1`$ have exactly $`ad-bc=0`$, since
  $`x_{03}^2\equiv0`$ on the line, which is a null generator of the cone of
  $`x_3`$. The invariants are $`x_{02}^2=\lambda D`$,
  $`x_{04}^2=-2\lambda\,p_1\cdot p_3`$ and $`x_{01}^2=s+\lambda D`$.
  - So $`a\propto x_{02}^2/x_{01}^2`$ and $`d\propto x_{04}^2/x_{01}^2`$
    are Möbius functions of $`\lambda`$ with simple zeros.
  - Since $`bc=ad`$ and $`b(0)=c(0)=0`$ (the cusp is the origin), $`b`$ and
    $`c`$ have simple zeros too.
  - So the line enters along the soft ray $`(1,1,1,1)`$. It meets the soft
    divisor at one point of its open torus, with direction
    $`(0.6131,-1.1730,-1.1730,2.2441)`$, all nonzero, on the strict
    transform of its own cone. It is transversal to the soft divisor
    there.
- *$`L_4`$ at $`x_4`$.* The same, in the chart of $`(Z_3,Z_4,Z_1,Z_2)`$.
- *Normal crossings at the junction.* At that point the divisor has two
  smooth components crossing normally, and the strict transform of the line
  lies in one of them.
  - The order of blow-ups matters: first the cusp fan, then the strict
    transform of the line.
  - In coordinates $`(\mu,q,t_1,t_2)`$ with divisor $`\{\mu q=0\}`$ and line
    $`\{q=t_1=t_2=0\}`$, with weight 2 on $`q`$ (the cone's equation) and 1
    on $`t`$, the blow-up of the strict transform is toric. So normal
    crossings are kept, in the orbifold sense.
  - This agrees with Lemma N away from $`x_3`$, because
    $`x_{03}^2=\alpha(1-\beta)-|y|^2\equiv\alpha(1-\beta)`$ modulo weight-2
    terms. At the junction the unit $`\alpha\to0`$, and Lemma N's
    coordinates degenerate there.
- *Two junctions away from the cusps.* $`x_3-p_1\in L_3\cap`$cone$`(x_1)`$
  and $`x_4+p_1\in L_4\cap`$cone$`(x_2)`$. They are transverse, and normal
  crossings hold there by a hand check. The chart of $`x_3`$ breaks down at
  $`x_3-p_1`$.
- *$`L_{12}`$.* It is the strict line $`a=b=c=0`$ of the edge $`(1,2)`$
  itself. Along it, $`d\propto x_{03}^2/x_{04}^2`$ with
  $`x_{03}^2=-\lambda D`$ and $`x_{04}^2=t+2\lambda\,p_1\cdot(x_2-x_4)`$:
  a Möbius function of $`\lambda`$ with a simple zero. Its blow-up is the
  edge ray $`(2,1,1,0)`$ of the cusp fan.

*Numerically*, with two failures recorded:
- *The first set-up.* L₃ and L₄ passed; for $`L_{12}`$ the formulation "$`d`$
  linear in $`\lambda`$" was imprecise ($`d`$ is Möbius), and its tolerance
  of $`10^{-6}`$ on $`d/\lambda`$ failed with $`9\times10^{-5}`$.
- *The second set-up* tested the exact identities above, with a flat
  tolerance of $`10^{-10}`$, and failed at $`\lambda=10^{-6}`$ with
  $`1.1\times10^{-10}`$.
  - A scaling check over $`\lambda=10^{-1}`$ to $`10^{-8}`$ found
    $`\lambda\cdot|ad-bc|/|ad|=8.07\times10^{-17}`$ at every
    $`\lambda`$: machine epsilon over $`\lambda`$.
  - That is the round-off of the chart solve near a cusp, which loses one
    digit per decade of closeness. The tolerance had not allowed for it.
  - More precisely (an internal review),
    $`\lambda|ad-bc|/|ad|=9.2,\ 8.2`$, then $`8.07\times10^{-17}`$ for
    $`\lambda\le10^{-3}`$. That is an absolute error of order $`\varepsilon`$
    in the chart coordinates, from the float64 twistors and the float64
    solve, hence a relative error $`\varepsilon/\lambda`$ in quantities of
    size $`\lambda`$. In 60-digit arithmetic on the same float64 twistors
    it is still $`1.3\times10^{-17}/\lambda`$.
  - The test now bounds the deviations by $`100\,\varepsilon/\lambda`$;
    the measured values are at most $`0.5\,\varepsilon/\lambda`$. That bound
    was set after the failure, on the basis of the scaling check. A cleaner
    test would use exact twistors.
  - The identities themselves are exact.

**Proposition H at $`\varepsilon=0`$.** Assume the hypotheses of
Proposition H. At $`\varepsilon=0`$ the chain swept by steps 1 and 2 has
boundary $`\Sigma-\Sigma_1`$ plus faces:

- on the edges, for step 2 (step 1 is the identity near them);
- on $`L_{12}`$, $`L_3`$, $`L_4`$, for step 2;
- at infinity, for both steps;
- at $`m=0`$.

Along suitable sequences of tubes the integrals over these faces tend to
zero. So $`\int_\Sigma=\int_{\Sigma_\sigma}=\int_{\Sigma_1}`$ at
$`\varepsilon=0`$. The step from $`\Sigma_1`$ to $`K`$ (step 3) is Lemma S's chain $`D_\delta`$,
with $`K`$ built with Lemma B's keyholes (an earlier version said "slice by slice"; run 41).

*Proof.*

1. *One majorant.*
   - Along step 1, by Lemma H5′, each $`1/|x_{0i}^2|`$ is at most
     $`c_6^{-1}/|x_{0i}^2(\Sigma_\sigma)|`$.
   - Along step 2, by Lemma H5, each is at most
     $`c_5^{-1}\max\big(1/|x_{0i}^2(\Sigma_\sigma)|,1/|x_{0i}^2(\Sigma_1)|\big)`$
     where $`b_i\ge0`$, and at most $`2/|x_{0i}^2|`$ elsewhere.
   - In every region of the proof of Lemma H4, the lower bounds for
     $`\Sigma_\sigma`$ and $`\Sigma_1`$ agree in form, up to constants,
     for all invariants but at most one. The exception to that is next to
     $`L_{12}`$ outside the cusp balls (parts 4 and 5), where
     $`x_{01}^2`$ and $`x_{02}^2`$ both differ. The differing invariants
     are:
     - the own cone, on its shell at a cusp (at $`x_1`$, $`x_2`$ also
       the $`(1,2)`$ partner, on a disjoint shell);
     - the cone of $`x_i`$ near $`L_i`$;
     - both cones of $`x_1`$, $`x_2`$ near $`L_{12}`$.

     With one exception $`j`$,
     $`\prod_i\max(\cdot,\cdot)\le C\prod_{k\ne j}M_k^{-1}\big(1/|x_{0j}^2(\Sigma_\sigma)|+1/|x_{0j}^2(\Sigma_1)|\big)`$,
     and both terms are integrable.

     Next to $`L_{12}`$ outside the cusp balls,
     $`|x_{01}^2(\Sigma_\sigma)|`$ and $`|x_{02}^2(\Sigma_\sigma)|`$ are
     bounded below: $`\hat b_1,\hat b_2\ge\kappa|D|\Psi/2>0`$ on
     $`L_{12}`$ beyond the cusps, and at infinity they are at least
     $`\varepsilon_\sigma/2`$. So the product there is at most $`C`$ times
     $`(1+1/|x_{01}^2(\Sigma_1)|)(1+1/|x_{02}^2(\Sigma_1)|)`$, times the
     common bounds of the other two invariants. Parts 4 and 5 of the
     proof of Lemma H4 integrate that.
   - At infinity, outside the slab, both chains are dominated by
     regulated integrands, $`I_{\varepsilon_\sigma}`$ and
     $`I_{\varepsilon_1}`$; take the smaller $`\varepsilon`$. Inside the
     slab $`\Sigma_\sigma`$ is dominated by $`I_{\varepsilon_\sigma}`$, and
     $`\Sigma_1`$ by the bound of part 5 of the proof of Lemma H4.
   - Along both steps
     $`|x_{0i}^2(U)|\le C\big(|x_{0i}^2(U_0)|+|x_{0i}^2(U_1)|\big)`$. So
     the logarithms in the weight are bounded by those at the ends, and
     the arguments stay in the strip of Lemma H3. The reason, along step 2 where $`b_i\ge0`$
     (write $`Q_t=x_{0i}^2(x+iU_t)`$, so $`x_{0i}^2=\operatorname{Re}Q_1`$, and $`|U_t^2|\le K_i`$):
     - in case (i) before Lemma H2″, $`|U_t^2|\le(\tfrac\theta2+2C_p)|\operatorname{Im}Q_t|`$, so
       $`|Q_t|\le(2+\tfrac\theta2+2C_p)(|Q_0|+|Q_1|)`$;
     - elsewhere $`K_i\le|x_{0i}^2|/2`$, or $`K_i\le\tfrac{w}{4h_0}\,2b_i\le\tfrac{w}{4h_0}|Q_0|`$ by (M) with the factor 2.
   - The maps are locally Lipschitz off the lines:
     - $`\sigma V`$ is the radial retraction of $`V`$ onto the ball of
       radius $`v_{\max}`$, and $`c`$ is a distance;
     - on the lines the jump of $`h`$ is in the direction $`p_1`$ (rank
       one);
     - along step 1 the transport $`(1-\sigma)V`$ is at most
       $`J|x-x_i|`$, and the tangential derivatives are bounded
       ($`|\nabla\sigma|\,|V|\le C`$).

   So the coefficient of the form on every chain of both families is
   dominated by one integrable function $`G`$ that does not depend on the
   parameter. The Jacobians are bounded off the line tubes, and are
   treated face by face in steps 3 to 5.
2. *Faces that shrink.*
   - If $`G`$ is integrable near a closed set $`S`$, then
     $`\int_0^{\delta_0}\big(\int_{\partial T_\delta(S)}G\big)d\delta<\infty`$
     (coarea), so $`\liminf_{\delta\to0}\delta\int_{\partial T_\delta}G=0`$.
     Likewise $`\liminf_{\varrho\to\infty}\varrho\int_{|x|=\varrho}G=0`$.
   - The face over $`\partial T_\delta`$ carries the form evaluated on
     $`[\tau_k+i\partial_{\tau_k}U,\ i\,\partial_tU]`$, with $`\tau_k`$
     tangent to $`\partial T_\delta`$. The transport pairs with the
     imaginary parts of the tangential columns, so its tangential part
     does not drop out.
3. *The edges* (step 2).
   - $`V`$ vanishes on the edges and is Lipschitz, so
     $`|\sigma V|\le C\delta`$ on $`\partial T_\delta`$.
   - *The closing edges.* There
     $`|h|\le(h_0/w)(|s_i|+|s_i-s_k|)\le C\delta`$ (Lemma H1) along the edge.
     Within $`C\delta`$ of a cusp, and on the cap beyond it, where all zeros can ask for one sign,
     $`|h|\le h_0d/\delta_1\le C\delta`$ by the cutoff. On sampled points, the caps included, the ratio $`|h|/\delta`$ is at
     most $`5.0\times10^{-5}`$ at $`(3,4)`$, $`6.9\times10^{-5}`$ at $`(4,1)`$ and $`1.9\times10^{-4}`$ at
     $`(2,3)`$, for $`\delta`$ from $`10^{-2}`$ down to $`10^{-30}`$ (review 58; earlier numbers left out the caps). So the
     transport is $`O(\delta)`$ there.
   - *The edge $`(1,2)`$.*
     - $`W=h\,p_1`$ is tangent to the edge, so it pairs only with
       $`\partial_{p_1}(\sigma V)`$.
     - Next to the edge only the frames of $`x_1`$, $`x_2`$ are on.
       Their potentials depend only on the coordinate across the edge,
       and $`y_\perp`$ does not change along $`p_1`$. So
       $`\partial_{p_1}V=(\partial_{p_1}m_1)V_1+(\partial_{p_1}m_2)V_2`$.
       This vanishes where $`|x_{03}^2|,|x_{04}^2|\ge2\delta_0`$ and is
       $`O(\delta)`$ elsewhere.
   - *The band across $`L_{12}\supset(1,2)`$.*
     - There $`\partial_\tau h`$ is of size $`h_0/\delta^2`$ on a band of
       angular width $`O(\delta)`$. It lies near
       $`\beta=\rho/(2|\alpha||s|)`$ on the half next to $`x_2`$, and near
       $`\beta=-\rho/(2(1+\alpha)|s|)`$ on the half next to $`x_1`$. Also
       $`\int|\partial_\theta h|\,d\theta=O(h_0)`$.
     - The form is of size $`\delta^{-4}`$ on that band, which carries a
       fixed fraction of $`\int_{\partial T_\delta}G`$. So off-$`p_1`$
       parts of size $`O(\delta)\cdot O(\delta)`$ would leave
       $`O(h_0\delta^{2\eta-1})`$.
     - What is needed, and holds, is
       $`|\partial_{p_1}V\wedge p_1\wedge V|=O(\delta^3)`$ on the band.
       It is zero where the weights are constant, and elsewhere
       $`V_1-V_2\in\mathbb Rp_1+O(\beta)`$ with $`\beta=O(\delta^2)`$
       there.
     - Numerically it is zero to 50 digits at
       $`\alpha=-0.5,-0.2,-0.97`$, and $`1.0\times10^{-10}\delta^3`$ at
       $`\alpha=-0.03`$.
     - The band term is then $`O(h_0\delta^{2\eta})`$.
   - *The cusps.* Next to each cusp the faces (the cap of the tube, the
     adjoining ends of the lateral tubes, and the bottom and side of the
     line tube) are handled by Lemma H7 below. An earlier version gave
     only a scaling estimate there. Writing it out showed two things:
     - the bound by one majorant for all $`t`$ (Lemma H5) does not suffice
       next to $`L_{12}`$;
     - the bottom of the line tube needs a pairing.
   - The face is therefore $`O(\delta\int_{\partial T_\delta}G)+o(1)`$,
     which tends to 0 along the sequence.
4. *The lines* (step 2).
   - $`h`$ is discontinuous on $`L_i`$, and so is $`U_t`$ for every
     $`t>0`$.
   - *For $`t\le1-\delta`$*, outside the edge tube,
     $`\operatorname{Im}x_{0i}^2\le-2\delta b_i+h_0|a_i|\le-\delta b_i`$
     near $`L_i`$. So the form is bounded there by some $`C(\delta)`$.
     Cut out $`\{\operatorname{dist}(x,L_i)<\delta',\ t\le1-\delta\}`$
     with $`\delta'\ll\delta`$. Its face is $`O(\delta')`$ by the
     rank-one argument of Lemma H3.
   - *For $`t>1-\delta`$*, cut out $`\{\operatorname{dist}(x,L_i)<\delta\}`$.
     - On its side, $`W\parallel L_i`$ is tangent and $`\sigma V`$ is
       bounded, so the main term is at most
       $`C\delta\int_{\partial T_\delta}G`$.
     - The rank-one term pairs with the column
       $`(1-t)\partial_{p_1}(\sigma V)`$, where $`1-t\le\delta`$, and
       contributes $`O(h_0\delta^{1+2\eta})`$.
     - Its bottom, the chain at $`t=1-\delta`$ over $`T_\delta`$, has
       Jacobian at most $`C(1+\delta|\nabla h|)`$ away from the cusps. It
       carries at most $`C\int_{T_\delta}G+O(h_0\delta^{1+2\eta})`$ there.
       Next to the cusps that bound fails; Lemma H7 (step 6) pairs the
       derivatives of $`h`$ there.
   - On the lines themselves the chain stays off the cones for $`t<1`$,
     since $`V\cdot n<0`$ there: $`B\ge\nu c_j\lambda^2`$ on $`L_3`$,
     $`L_4`$, and $`\kappa|D|\Psi/2>0`$ on $`L_{12}`$ beyond the cusps.
5. *Infinity and $`m=0`$.*
   - *Step 2.* The transport is bounded,
     $`|W-\sigma V|\le h_0|p_1|+v_{\max}`$, so the side at radius
     $`\varrho`$ carries at most $`C\int_{|x|=\varrho}G`$.
   - *Step 1.* The transport $`(1-\sigma)V`$ is at most $`J\varrho`$ and
     the tangential columns are bounded, so the side carries at most
     $`C\varrho\int_{|x|=\varrho}G`$.
   - Both tend to 0 along a sequence $`\varrho_n\to\infty`$ (step 2).
   - Where the lines cross the sphere $`|x|=\varrho`$, the rank-one term
     contributes at most $`O(h_0v_{\max}\varrho^{2\eta-3})`$.
   - *The face $`m=\varepsilon'`$.* Take $`\varepsilon'\to0`$ first, at
     fixed tubes and fixed $`\varrho`$.
     - On what remains the form is bounded, so the face is
       $`O(\varepsilon'^{2\eta})`$.
     - Near the edges the step-1 chain is degenerate ($`\sigma=1`$), so
       it has no face there.
     - Theorem 13.3 used the regulator here instead. Alternatively,
       $`\int_0^1\varepsilon'^{2\eta-1}\big(\int_{m=\varepsilon'}G\big)d\varepsilon'=\int G<\infty`$
       gives a sequence.
6. *Conclusion.* Apply Stokes' theorem on the chain with these tubes cut
   out. Then take the limits in this order:
   - $`\varepsilon'\to0`$;
   - then $`\delta'\to0`$;
   - then the radii of the tubes around the edges and the lines, and
     $`\varrho\to\infty`$, along the sequences of step 2.

   This gives $`\int_\Sigma=\int_{\Sigma_\sigma}=\int_{\Sigma_1}`$ at
   $`\varepsilon=0`$. $`\blacksquare`$

This removes the regulator from the step from $`\Sigma`$ to
$`\Sigma_1`$. A first internal review found gaps:

- the shrunk contour and the shrink step (Lemma H5′, new);
- the right side of (M) next to the closing edges inside the cusp balls (that
  correction was itself wrong beyond $`x_3`$ and $`x_4`$; Lemma H2″ replaces it);
- the rank-one band at the edge $`(1,2)`$;
- the lines for $`t<1`$;
- the order of the limits.

These corrections are applied above. A second internal review found the
step proved in substance. It also found seven local errors, now
corrected:
- two invariants that differ next to $`L_{12}`$;
- the closing-edge bound on the other cone;
- the outer-zone constants of Lemma H5′;
- the floor at infinity of the shrunk contour;
- the float64 reach of `shrink_uniform_bound`;
- the size of the failure of the cutoff bound;
- the location of the band.

**Lemma H5″ (the margin along step 2, with its time dependence).** Off the
edges, at points where $`b_i\ge0`$, for $`0\le t\le1`$,

```math
|x_{0i}^2(x+iU_t)|\ \ge\ \frac{h_0}{w}\,\max\big(|x_{0i}^2|,\ 2(1-t)\,b_i\big).
```

*Proof.* With the notation of the proof of Lemma H5 ($`u=1-t`$,
$`X=x_{0i}^2`$, $`I_0=2b_i`$, $`I_1=h\,a_i`$, $`\operatorname{Re}=X-uA`$,
$`|A|\le K_i`$, $`\operatorname{Im}=-uI_0+(1-u)I_1`$):

- *$`|X|>2K_i`$.* Then $`|\operatorname{Re}|\ge|X|/2`$.
  - Right side ($`I_1\le0`$): $`|\operatorname{Im}|\ge uI_0`$, so the modulus
    is at least $`\tfrac12\max(|X|,uI_0)`$.
  - Wrong side: $`I_1\le(h_0/w)|X|`$ (Lemma H1). If
    $`uI_0\ge2(h_0/w)|X|`$, then $`\operatorname{Im}\le-uI_0/2`$. Otherwise
    $`uI_0<|X|`$. Either way the modulus is at least
    $`\tfrac12\max(|X|,uI_0)`$.
- *$`|X|\le2K_i`$, right side, $`|a_i|\ge c\min(1,d)`$, inner zone.* Lemma H2″, second bound, with
  $`1/(1+\theta/2+2C_p)\ge h_0/w`$.
- *Elsewhere where $`|X|\le2K_i`$.* By (M) with the factor 2, $`I_0\ge(4h_0/w)K_i\ge(2h_0/w)|X|`$.
  - If $`u|A|\le|X|/2`$, as in the first case.
  - If $`u|A|>|X|/2`$, then $`|X|<2uK_i`$, so $`uI_0>(2h_0/w)|X|`$. On the
    right side $`|\operatorname{Im}|\ge uI_0`$. On the wrong side
    $`\operatorname{Im}\le-uI_0+2u(h_0/w)K_i\le-uI_0/2`$. In both cases the
    modulus is at least $`(h_0/w)\max(|X|,uI_0)`$. $`\blacksquare`$

Lemma H5 used only the minimum over the two ends. The cusp caps need the
term $`(1-t)b_i`$: next to $`L_{12}`$ at $`x_1`$ and $`x_2`$ the bound by the
minimum alone does not make the cap faces small (below).

**Lemma H7 (the faces next to the cusps).** Let $`x_j`$ be a cusp and
$`F_\delta(x_j)=\partial T_\delta\cap B_{2\delta}(x_j)`$: the cap of the edge
tube at $`x_j`$ and the adjoining ends of the lateral tubes.
- The line $`L_j`$ leaves $`T_\delta`$ through $`F_\delta(x_j)`$,
  transversally, with the Euclidean tube:
  - $`L_3`$ through the lateral tube of $`(2,3)`$ at $`1.456\delta`$ from
    $`x_3`$ ($`|\hat p_1\cdot\text{normal}|=0.687`$);
  - $`L_4`$ through that of $`(4,1)`$ at $`1.040\delta`$ from $`x_4`$
    ($`0.962`$);
  - $`L_{12}`$ beyond $`x_2`$ well inside the cap, and beyond $`x_1`$ at
    $`15.9^\circ`$ from the seam with the tube of $`(4,1)`$.
- The other crossings, of $`L_3`$ at $`x_3`$ (direction $`-p_1`$) and of
  $`L_4`$ at $`x_4`$ (direction $`+p_1`$), lie on the seam with the tube of
  $`(3,4)`$: $`p_1`$ is Euclidean-orthogonal to $`p_3`$.

Let $`f_j(\delta)`$ be the integral of the modulus of the form over three
pieces:
- the face of step 2 over $`F_\delta(x_j)`$, for $`t\in[0,1]`$, minus the
  line tubes (radius $`\delta`$ for $`t>1-\delta`$, radius $`\delta'`$ for
  $`t\le1-\delta`$);
- the bottom of the line tube, $`t=1-\delta`$, over
  $`T_\delta(L_j)\cap B_r(x_j)`$, with $`r`$ the radius of step 2;
- its side for $`t>1-\delta`$ in the same ball.

Then, for $`0<\eta<\tfrac12`$ and $`\delta`$ small,

```math
f_j(\delta)\ \le\ C\Big(\delta\int_{F_\delta(x_j)}G\;+\;\int_{T_\delta(L_j)\cap B_r(x_j)}G\;+\;\delta^{\eta}L_\delta^2\Big),\qquad L_\delta=1+\log\tfrac1\delta .
```

- The first term has finite $`\int d\delta/\delta`$ by coarea.
- The second tends to 0 for every $`\delta\to0`$ by absolute continuity,
  since the region shrinks.
- The third tends to 0.

So the faces tend to zero along the sequences of step 2 of the proof of
Proposition H at $`\varepsilon=0`$ (with $`F_\delta\subset\partial T_\delta`$).

*Proof.*

1. *The determinant.* On the face the columns are
   $`c_k+it(\partial_kh)p_1`$ with $`c_k=\tau_k+i(1-t)\partial_k(\sigma V)`$
   ($`k=1,2,3`$, $`\tau_k`$ tangent to the face), and
   $`i\partial_tU_t=i(hp_1-\sigma V)`$. Terms with $`p_1`$ in two columns
   vanish. So the determinant is a main part, at most
   $`C(|h|+|\sigma V|)\le C\delta`$, plus exactly

   ```math
   R=-t\,\det[c_1,c_2,c_3,p_1]\sum_k\partial_kh\;w_k ,
   ```

   with $`w_k`$ the coefficients of $`\sigma V`$ in the basis
   $`(p_1,c_1,c_2,c_3)`$.
   - To first order $`w=v-i(1-t)P\,D(\sigma V)\,P\sigma V`$, where $`v`$ is
     the coefficient vector of $`P\sigma V`$ and $`P`$ the projection onto
     the face along $`p_1`$; the higher orders are powers of
     $`P\,D(\sigma V)`$.
   - So $`R`$ is the derivative of $`h`$ along $`P\sigma V`$, up to factors
     $`1+O(|D(\sigma V)|)`$ applied to the same components.
   - The main part contributes at most $`C\delta\int_{F_\delta}G`$, with
     $`G`$ the majorant of step 1.
   - Where $`p_1`$ is tangent to the face (the lateral pieces of the tube
     of $`(1,2)`$ at $`x_1`$, $`x_2`$, and their seam with the cap), the
     basis $`(p_1,c_k)`$ degenerates. Use the regular form instead:
     $`R=-t\big(\det[\tau,p_1]\,\partial_{\sigma V}h-\det[\tau,\sigma V]\,\partial_{p_1}h\big)`$
     (to first order in $`D(\sigma V)`$; checked numerically to
     $`8\times10^{-12}`$).
     - On those pieces $`\det[\tau,p_1]=0`$.
     - Inside $`B_{2\delta}(x_2)`$ at $`\alpha\le0`$, $`\partial_{p_1}V=0`$
       exactly, and $`\partial_{p_1}h`$ is bounded ($`s_*`$ moves with $`x`$
       along $`p_1`$).
     - So there $`R=O(|\partial_{p_1}h||\sigma V|)=O(\delta)`$, which is part
       of the main part.
2. *Near the cusp only its frame is on.* The weight of frame $`k`$ is
   $`m_k=\operatorname{smoothstep}(|x_{0,k+2}^2|/\delta_0-1)`$, and
   $`x_{0,k+2}^2(x_j)=0`$ for every $`k\ne j`$. So in $`B_r(x_j)`$ with
   $`r^2+2\sqrt2\,r\le\delta_0`$ ($`r\le0.0088`$ for the default contour)
   only the frame of $`x_j`$ is on; the blend is 0 there, and $`\sigma=1`$
   once $`|V|\le v_{\max}`$. Hence
   $`V=\kappa'(d_0p_{j-1}+d_1p_j)+\nu\,y_\perp`$ exactly, with
   $`d=\nabla\Psi`$ in the frame coordinates and
   $`\kappa'=-\operatorname{sign}(D_j)\kappa`$. In particular:
   - At $`x_2`$, next to $`L_{12}`$: $`V=\kappa\alpha^2p_2+\nu y_\perp`$,
     plus $`-\kappa\beta^2p_1`$ for $`\beta<0`$. At $`x_1`$: the same with
     $`p_4`$ and the roles of $`\alpha`$, $`\beta`$ exchanged. On the face,
     $`\alpha=\delta/|p_1|_E\,(1+O(\beta_0^2))`$.
   - $`DV`$ maps $`p_1\mapsto2\kappa\alpha p_2`$,
     $`p_2\mapsto\kappa\phi''(-\beta)p_1`$ and $`y\mapsto\nu y`$. So the
     correction in step 1 changes the $`p_2`$- and $`y`$-components only by
     factors $`1+O(\nu+\kappa\delta)`$.
   - The margins next to $`L_{12}`$ are
     $`b_P\ge\kappa|D|\alpha^2/2`$ (the $`(1,2)`$ partner) and
     $`b_j\ge\kappa|D|\alpha^3/2+\nu\rho`$ (the own cone).
   - At $`x_3`$, $`x_4`$, $`p_1`$ has a part transverse to the frame, and
     next to $`L_j`$, $`b_j\ge c_3\delta^2`$ with $`c_3>0`$ (the term
     $`\nu\rho`$).
3. *The gradient of $`h`$.* Off the lines
   $`h=h_0(d/\delta_1)\tanh(s_*/w)`$, with $`s_*`$ the midpoint of the two
   ends of the gap. Each end is a zero $`s_i=-X_i/a_i`$, and
   $`\nabla s_i=-(\nabla X_i+s_i\nabla a_i)/a_i`$.
   - The adjacent zeros (across closing edges) and the far zero have
     $`|a_i|\ge c`$ and $`|s_i|\le S_1`$ (Lemma H4, part 3), so
     $`|\nabla s_i|\le C`$.
   - The own zero and, at $`x_1`$, $`x_2`$, the partner have $`a=a_j`$, so
     they are in one group, and at most one of them is an end. If it is,
     $`\operatorname{sech}^2(s_*/w)\le Ce^{-|s_J|/w}`$.
4. *Away from the crossing of $`L_j`$.* In the rescaled variable
   $`\hat y=(x-x_j)/\delta`$, write $`a_j=\delta\hat a`$.
   - Where $`|\hat a|\ge\alpha_0`$: $`|\nabla h|\le Ch_0/\delta_1`$, and
     $`R`$ is part of the main part.
   - Where $`|\hat a|<\alpha_0`$, away from the crossing: there
     $`|\hat X_J|\ge\xi_0`$, so $`|s_J|\ge\xi_0\delta/|\hat a|`$ and
     $`|\nabla h|\le C\min(\delta/\hat a^2,1/\delta)`$.
     - At $`x_3`$, $`x_4`$, with $`|\sigma V|\le\Lambda\delta`$, this
       contributes $`O(\delta^{2\eta})`$.
     - At $`x_1`$, $`x_2`$ the partner's invariant $`X_P=X_j+a`$ is also
       $`O(\delta^2)`$ where $`|a|\lesssim\delta^2/w`$, so the unpaired bound
       is too weak there. Use the pairing of step 1.
       - If the own zero is the end:
         $`|\partial_{P\sigma V}s_J|\operatorname{sech}^2(s_*/w)\le C(\kappa\alpha^2\rho/a^2+\nu\rho/|a|)e^{-\xi_0\delta^2/(w|a|)}\le C(\kappa w^2+\nu w)`$.
       - If the partner is the end: then $`\rho<2|a|`$, and
         $`|X_J|\ge\xi_0\delta^2`$ forces $`|a|\ge\xi_0\delta^2/3`$, so
         $`|\partial_{P\sigma V}s_P|\le C(\kappa/\xi_0+\nu)`$.
       - Either way $`|R|=O(\delta)`$, which is part of the main part.
5. *Next to the crossing.* Take coordinates adapted to $`L_j`$:
   $`x-x_j=\alpha p_1+\dots`$, $`a=a_j`$, the transverse $`y`$ and
   $`\rho=|y|^2`$ (with the extra dimensions of $`D=4+2\eta`$ in $`y`$:
   their field component is $`\nu e`$, and $`W`$ has none). Then
   $`X_j=\alpha a-\rho`$ and $`s_j=-\alpha+\rho/a`$; at $`x_1`$, $`x_2`$,
   $`X_P=X_j\pm a`$ and $`s_P=s_j\mp1`$. Near the crossing
   $`\operatorname{dist}(x,L_j)<\delta`$, so only $`t\le1-\delta`$ enters.
   - *At $`x_3`$, $`x_4`$.* One small invariant; the other three are at
     least $`c\delta`$, $`c\delta`$, $`c`$. By Lemma H5″ and
     $`b_j\ge c_3\delta^2`$,
     $`\int dt\,|\omega_t|\le CL_\delta/(\delta^2\max(|X_j|,c_3\delta^2))`$,
     and on $`\rho\le(\beta_0\delta)^2`$,
     $`1/\max(|X_j|,c_3\delta^2)\le C/\rho`$. With $`|\sigma V|\le\Lambda\delta`$
     and the factor $`e^{-|s_j|/w}`$, the rank-one part is at most
     $`CL_\delta\int\!\!\int(\rho/a^2+\sqrt\rho/|a|)e^{-\rho/(w|a|)}\,da\,\rho^{\eta-1}d\rho`$.
     Since $`\int(\rho/a^2)e^{-\rho/(w|a|)}da=w`$, this is
     $`O(\delta^{2\eta}L_\delta)`$.
   - *At $`x_1`$, $`x_2`$, own zero at the end* ($`a<0`$ at $`x_2`$). The
     time integral is at most
     $`CL_\delta/(\delta\max(|a|,\kappa\delta^2)\rho)`$. By the pairing,
     $`|R|\le C(h_0\delta/(\delta_1w))\operatorname{sech}^2(s_*/w)(\kappa\delta^2\rho/a^2+\nu\rho/|a|)`$.
     The $`\kappa`$-term gives
     $`CL_\delta\int\!\!\int\kappa\delta^2e^{-\rho/(w|a|)}/(a^2\max(|a|,\kappa\delta^2))\,da\,\rho^\eta d\rho`$.
     Its $`a`$-integral is at most $`C(w/\rho)\min(1,w\kappa\delta^2/\rho)`$,
     which gives $`O((\kappa\delta^2)^\eta L_\delta)`$. The $`\nu`$-term gives
     $`O(\nu\delta^{2\eta}L_\delta)`$.
   - *At $`x_1`$, $`x_2`$, the other side* ($`a>0`$ at $`x_2`$). Here the
     partner is the end only for $`\rho<|a|(1+|a|/|D|)`$. There
     $`|s_*|\ge1/2-O(\delta)`$, so $`\operatorname{sech}^2\le4e^{-(1-O(\delta))/w}`$; the
     own zero is never an end on this side. The partner's cone,
     $`\rho=(1+\alpha)|a|`$, lies just outside that region. The own cone,
     $`\rho=\alpha|a|`$, is cut off by $`b_j\ge\nu\rho`$, at the cost of a
     factor $`\log(1/\nu)`$. The contribution is $`O((\kappa\delta^2)^\eta L_\delta^2)`$
     even with $`\operatorname{sech}^2\le1`$.
6. *The bottom of the line tube* ($`t=1-\delta`$ over
   $`T_\delta(L_j)\cap B_r(x_j)`$). The Jacobian of
   $`x\mapsto x+iU_{1-\delta}(x)`$ is
   $`\det(I+i\delta D(\sigma V)+i(1-\delta)p_1\otimes\nabla h)`$.
   - Its rank-one part is $`(1-\delta)\partial_{p_1}h`$, which is bounded.
   - The first-order correction is $`\delta\,\nabla h\cdot\partial_{p_1}(\sigma V)`$.
     - At $`x_1`$, $`x_2`$, $`\partial_{p_1}V=2\kappa\alpha p_2`$ has no
       $`y`$-component, and under $`DV`$ the vector $`p_1`$ maps only into
       $`\operatorname{span}(p_1,p_2)`$. So $`\partial_ah`$ is paired with
       $`2\delta\kappa\alpha|D|`$, and $`\partial_yh`$ is not paired at any
       order.
     - At $`x_3`$, $`x_4`$ it is $`\partial_{p_1^\perp}h`$ against the constant
       vector $`\delta\nu p_1^\perp`$; the unpaired bound is
       $`O(\nu\delta^{1+2\eta})`$.
   - There is no time integral at the bottom: Lemma H5″ is used pointwise
     at $`1-t=\delta`$. That moves the partner's cutoff from
     $`\kappa\delta^2`$ to $`\kappa\delta^3`$, and gives the own cone a factor
     $`\log(1/(\delta\nu))\le CL_\delta`$.
   - Inside $`B_{2\delta}(x_j)`$ this gives $`O((\kappa\delta^3)^\eta L_\delta)`$.
   - In the zone $`2\delta<|x-x_j|<r`$ the same pairing at distance
     $`\alpha`$ from the cusp gives
     $`\int_{2\delta}^r(\delta\kappa)^\eta\alpha^{2\eta-1}d\alpha=O((\kappa\delta)^\eta r^{2\eta})`$.
     - The unpaired bound "Jacobian at most $`C(1+\delta|\nabla h|)`$" of
       step 4 of the proof does not cover that zone at $`x_1`$, $`x_2`$: an
       internal review measured it growing as $`\delta\to0`$ (table below).
   - The main part of the bottom (Jacobian about 1) is at most
     $`C\int_{T_\delta(L_j)\cap B_r}G`$.
   - *The side of the line tube for $`t>1-\delta`$ in the same ball.* The
     column along $`p_1`$ is $`p_1+i(1-t)\partial_{p_1}(\sigma V)+it\,\partial_{p_1}h\,p_1`$.
     So the angular derivatives of $`h`$ meet only
     $`(1-t)\partial_{p_1}(\sigma V)`$, the same pairing as at the bottom,
     with $`1-t\le\delta`$; over $`t\in(1-\delta,1)`$ this is at most $`\delta`$
     times the bottom's integrand. Checked numerically at $`x_2`$ (below).
7. Summing gives the inequality of the statement. At fixed $`\delta`$,
   $`f_j`$ is finite, since $`b_j>0`$ next to the crossing for
   $`t\le1-\delta`$. $`\blacksquare`$

*With Lemma H5 alone the bound fails.* Without the term $`(1-t)b_i`$, the
time integral next to $`L_{12}`$ is $`1/(|X_P||X_j|)`$. The
$`a`$-integral of the $`\kappa`$-term is then $`C\kappa\delta^2(w/\rho)^2`$,
which leaves $`\int\rho^{\eta-2}d\rho`$; that diverges at the line. This
shows that the bound fails, not that the face diverges.

*Checks* (criteria fixed before each run; failures kept; `contour_homology.time_margin_ratio`
for Lemma H5″):

- The local model of the null field next to $`L_{12}`$ at $`x_2`$ holds:
  $`|\partial_yh|=(h_0c/w)\operatorname{sech}^2(s_*/w)|y|/|a|`$ to 4 %, with the
  predicted growth $`|a|^{-1/2}`$ at fixed $`\rho/|a|`$ (exponents $`-0.48`$,
  $`-0.49`$).
- Lemma H5″ next to $`L_{12}`$ at $`x_2`$: the smallest ratio of
  $`|x_{0J}^2(U_t)|`$ to $`\max(|X_J|,(1-t)b_J)`$ is 1, on 7 872 points.
- A double-precision run on the slice $`\alpha=\delta`$ at $`x_2`$ (a
  surface transverse to $`L_{12}`$ standing in for the face):
  - its prediction (growth of the rank-one part like $`1/\delta`$, from a
    wrong pairing) failed;
  - it did not reach within about $`10^{-9}`$ of $`L_{12}`$, and its value
    grew as the cutoff was lowered.

  The exact local model below supersedes it.
- The exact local model at $`x_2`$, computed from scalars down to
  $`10^{-28}\delta`$ from $`L_{12}`$:
  - The first prediction (growth by at most a factor 10 from
    $`\delta=10^{-2}`$ to $`10^{-5}`$) failed: the factor was 12.6. The
    growth is $`\log^2(1/\delta)`$ in four dimensions: $`\sqrt{R_1}`$ rises by
    0.0178, 0.0163, 0.0163 per decade.
  - The second run's predictions passed:
    - the $`\log^2`$ fit predicts $`\delta=10^{-6},10^{-7},10^{-8}`$ to 5 %;
    - with the measure $`\rho^\eta d\rho`$ at $`\eta=0.2`$ the face falls by
      a factor 0.039 from $`\delta=10^{-4}`$ to $`10^{-8}`$;
    - lowering the cutoffs at the line by $`10^6`$ changes the value by
      8 %.
- An internal review built its own local model at $`x_2`$, on the actual
  sphere, with the angle of $`y`$ integrated and an analytic $`\nabla h`$.
  It agrees with the code to $`10^{-7}`$ and finds the same behaviour:
  - $`\log^2`$ growth in four dimensions; its own criterion of at most a
    factor 10 from $`10^{-2}`$ to $`10^{-6}`$ also failed, with 18.3;
  - a factor 0.113 at $`\eta=0.2`$, from $`\delta=10^{-2}`$ to $`10^{-6}`$.
- For the bottom of the line tube, the review computed two regions at
  $`\eta=0.2`$:
  - beyond $`x_2`$, for $`\delta<|x-x_2|<10\delta`$, in the box
    $`|a|<0.2\delta`$, $`\rho<(0.2\delta)^2`$, at one angle of $`y`$: the
    total falls from 69.8 to 6.4 and the singular part from
    $`3.0\times10^{-7}`$ to $`3.4\times10^{-8}`$, for $`\delta`$ from
    $`10^{-2}`$ to $`10^{-5}`$;
  - in the zone $`2\delta<|x-x_2|<0.0088`$, at
    $`\delta=10^{-3},10^{-4},10^{-5},10^{-6}`$:

    | | $`10^{-3}`$ | $`10^{-4}`$ | $`10^{-5}`$ | $`10^{-6}`$ |
    | --- | --- | --- | --- | --- |
    | singular part | $`2.8\times10^{-7}`$ | $`2.9\times10^{-7}`$ | $`2.4\times10^{-7}`$ | $`1.5\times10^{-7}`$ |
    | unpaired bound | $`2.8\times10^3`$ | $`1.1\times10^4`$ | $`3.8\times10^4`$ | $`1.0\times10^5`$ |

    The actual singular part tends to 0 (a factor 0.63 in the last
    decade). The unpaired bound of step 4 grows, so step 6's pairing is
    needed there.
- The side of the line tube around $`L_{12}`$ beyond $`x_2`$, for
  $`t\in(1-\delta,1)`$, on the review's exact local model (only the frame
  of $`x_2`$ on, analytic $`\nabla h`$; not in the package): Euclidean radius
  $`\delta`$, $`\delta\le\alpha'\le10\delta`$ along $`p_1`$, the whole
  transverse sphere. The singular part is the part of the determinant that
  contains the derivatives of $`h`$ other than $`\partial_{p_1}h`$. Criteria
  fixed before the run:
  - it vanishes linearly in $`1-t`$. That is the structure of step 6, so
    this is a consistency check: 85 096 of 85 096 points;
  - $`S(\delta)`$, its integral over the side and $`t\in(1-\delta,1)`$ with
    $`\rho^\eta`$ at $`\eta=0.2`$, falls by at least half from
    $`\delta=10^{-2}`$ to $`10^{-4}`$: it is $`9.8\times10^{-25}`$,
    $`4.7\times10^{-26}`$, $`4.4\times10^{-29}`$ at
    $`\delta=10^{-2},10^{-3},10^{-4}`$;
  - $`S(\delta)\le\delta I(\delta)`$, with $`I`$ the integral of the side's
    integrand at $`1-t=\delta`$: $`\delta I=4.1\times10^{-8}`$,
    $`1.8\times10^{-9}`$, $`8.0\times10^{-11}`$.

  The first run failed the first criterion (0 of 13 643 points). It
  computed the singular part as the difference of two determinants, about
  $`10^{-19}`$ of each, below double precision. The second run, with the
  criteria unchanged, expands that difference by multilinearity (only terms
  with one extra $`p_1`$-column survive), so nothing cancels.
- At $`x_3`$ (double precision, on the slice $`\alpha=\delta`$, which
  stands in for the lateral face crossed by $`L_3`$ at $`1.456\delta`$): the
  face bound is $`5.99\times10^{-6}`$, $`4.79\times10^{-6}`$,
  $`4.76\times10^{-6}`$ at $`\delta=10^{-2},10^{-3},10^{-4}`$, with 24 points
  skipped at $`10^{-4}`$, and the rank-one part falls.

The faces next to the cusps are now written out (Lemmas H5″ and H7,
reviewed internally twice, with corrections). Condition 2 of GATE_6_PROOF
asks for more:

- *A resolved complement.* The relative faces lie in the polar divisor,
  on the edges and on $`L_{12}`$, $`L_3`$, $`L_4`$, and are not put in a
  resolved complement. The faces on the lines are not on edges, so the
  weighted blow-up of the edges does not resolve them.
- *One chain to $`K`$.* The passage from $`\Sigma_1`$ to $`K`$ is a family
  of slice homologies over the base minus three points, joined by
  Fubini, not one chain.
- *The capped lift.* Condition 2 compares with the geometric cycle of the
  capped lift (GATE_6_PROOF sections 2 to 5), which the position-space
  route does not use.

What is proved and what is not:

- *Proofs*, resting on Theorems 13.2 and 13.3:
  - Lemma H1;
  - the reduction of step (2) to (M);
  - Lemma H3;
  - the proof of (b).
- *Lemma H2* is proved: near the edges and the cusps by the local
  structure, and away from them by the lower bound
  $`B\ge1.2\times10^{-24}`$ (about ten times what (M″) needs), with the
  constants of the certificate. The lower bound was reviewed, with four
  corrections. Numerically, with $`v_{\max}=h_0=10^{-6}`$,
  $`w=0.05`$ and $`\delta_1=0.02`$:
  - `margin_survey` (300 points per family and cone) finds the ratio in
    (M) at most $`3\times10^{-7}`$. On the 109 wrong-side points near the
    lines it is at most $`2\times10^{-9}`$.
  - `cusp_line_scan` at 60 digits, on the zero set of the real part near
    each cusp and its line, down to $`10^{-13}`$ from the cusp, finds
    the following. With the cutoff, $`\operatorname{Im}`$ equals minus its
    scale at all 5 868 points, so the null term is negligible there.
    Without the cutoff it reaches $`+0.51`$ of its scale near $`x_3`$ (a
    zero nearby) and $`-0.04`$ near $`x_4`$. Near $`x_1`$ and $`x_2`$ it
    stays at $`-1`$, since on that grid no zero of the real part lies on
    the wrong side. The grid has $`\mu>0`$ only, so it does not reach
    $`L_{12}`$ behind $`x_1`$ or beyond $`x_2`$; there a review checked
    (M) at 120 digits (ratio $`3\times10^{-9}`$).
- *Lemma H4* is proved region by region: compactness away from the
  edges, cusps and lines; the strip bounds of part 2 with GATE_6_CONTOUR
  Lemma 8; the three local bounds at the cusps (part 3), whose loss on
  one cone costs only a logarithm; the parabolic estimate near the
  lines; and Lemma 13.1′ outside a slab. Some constants are given by
  compactness rather than computed. It was reviewed, with ten
  corrections, all made. One of them added the causal proof that the two
  groups of zeros never interleave, which was surveyed before. Numerically:
  - the local bounds hold on the sampled points with ratios at least
    0.45, $`2.9\times10^{-4}`$ and 0.707 (table above);
  - near each cusp the end chain dominates the contour with ratio about
    1 on the two adjacent cones. The ratio falls linearly in $`d`$ on the
    cusp's own cone, and also on the $`(1,2)`$ partner at $`x_1`$ and
    $`x_2`$ (down to about $`10^{-4}`$ at $`d=10^{-6}`$; `cusp_domination`);
  - along rays to $`x_2`$, $`x_3`$, $`x_4`$ the review found the
    end-chain transverse density within a bounded factor of the model
    density of section 10, with no growth in powers.
- *Checks on the steps:*
  - `survey` (n = 200, seed 0, with the cutoff): no interleaving, and
    $`h\,a_i<0`$ at every zero. The margin is $`1.4\times10^{-3}`$, and
    the zero moves by at most $`4\times10^{-9}`$ of half the gap. Within
    $`10^{-3}`$ of an edge, and away from the cusps, the margin is at
    least $`0.09`$ for $`t\ge0.1`$.
  - Step (3), at four slices: `alpha_only_slice` agrees with the keyhole
    sum extrapolated to $`\varepsilon=0`$.
- *The earlier review's probes.* It made 13 000 four-dimensional Newton
  probes and found no zero for $`t<1`$, with a smallest relative margin
  of 0.83. Those probes used no cutoff and float64 scales. They are
  consistent with the zero above, which lies below their resolution.

So, for spacelike diagonals and $`0<\eta<\tfrac12`$, the passage from
$`\Sigma`$ to the keyhole chain is a homology in the sense above: at
fixed $`\varepsilon`$, then $`\varepsilon\to0`$ on the integrals.
Faces on the edges and the three lines have period zero in that sense.
It was reviewed, with corrections, including Lemma H4 in its present
form. The regularisation of $`K`$ near the divisors, which gives
the poles, is then that of Propositions A″, R and R′.

*Timelike diagonals.* The construction stops at step (2). With $`s=1`$,
$`t=-T`$, $`0<T<1`$ and $`0<\beta<1`$, the zeros of $`x_{01}^2`$ (which
needs $`h<0`$) and of $`x_{03}^2`$ (which needs $`h>0`$) coincide on
$`\rho=\beta(1-\beta)`$, away from the edges. There no null field is
admissible, and no deformation in $`\alpha`$ at real $`(\beta,y_\perp)`$
avoids the pinch: the chain must keep an imaginary transverse part, as
$`\Sigma`$ does. The keyhole chain over the real transverse domain is
therefore not the right target for that piece. With a single change of
sign the field fails on the whole region $`\rho<\beta(1-\beta)`$, where
the zeros of $`x_{01}^2`$, $`x_{03}^2`$ and $`x_{02}^2`$ alternate.
(`tests/test_contour_homology.py` checks the pinch on the surface, for
$`\beta`$ below and above $`T`$.)

*A candidate chain for a timelike diagonal (not proved).* This is the first candidate. Lemma TR below rotates the
base in another way, which does not have to be switched off at the chords. Rotate the
transverse plane, $`y\to(1+i\nu)y`$, as the frame fields of $`\Sigma`$
do near the edges ($`\rho\to(1+i\nu)^2\rho`$). In the cusp-local form of
the slice, $`x_{0i}^2=a_i\alpha+C_i`$
(`contour_homology.timelike_rotated_zeros`), three things follow.

- The constants of $`x_{02}^2`$, $`x_{01}^2`$ and $`x_{03}^2`$ get
  imaginary part $`-2\nu\rho`$: the Feynman sign, with $`\varepsilon`$
  replaced by $`2\nu\rho`$. So on the real $`\alpha`$-line these three
  zeros already lie on the sides the contour needs, with margins
  $`m_i=2\nu\rho/|a_i|`$.
- On the pinch sphere the rotated zeros of $`x_{01}^2`$ and $`x_{03}^2`$
  differ by exactly $`\nu(2i-\nu)`$, in the order the contour needs. The
  pinch is resolved.
- Only $`x_{04}^2`$ can be on the wrong side. Its constant has imaginary
  part $`\nu r(c\cos\vartheta-2r)`$, positive exactly on the open disk
  with diameter $`[0,y_4]`$ ($`c\cos\vartheta>2r`$), which has $`y_4`$ on
  its boundary. There a null
  field $`h`$ with a bump of the needed sign at its zero is enough. The
  slope any such $`h`$ needs is
  $`\max\big(0,-(m_i+m_j)\big)/|r_i-r_j|`$ over zeros of opposite need,
  with $`r_i`$ the real parts (`timelike_required_slope`).

Numerically:

- Within 2 % of the pinch sphere, a field of Gaussian bumps separates
  every zero, on $`3\times40\,000`$ slices ($`T=0.3,0.727,0.9`$,
  $`\nu=0.05`$; margin at least 0.33).
- With a constant rotation the slope is not bounded. Near the chord of
  the edge $`(3,4)`$ (the segment from the base point of $`L_4`$ to that
  of $`L_3`$) the real separation
  $`\alpha_4-\alpha_3=f_{34}/((\beta-T)(1-\beta))`$ has a minimum 0 on
  the chord. A small imaginary displacement of the base therefore moves
  the two zeros apart horizontally, and the order of their imaginary
  parts changes sign around the chord. At a distance of order $`\nu`$
  the real parts coincide with the imaginary parts in the wrong order:
  44 such points on 96 rays at $`T=0.727`$, $`\nu=0.05`$. No graph
  $`\alpha+ih(\alpha)`$ separates them there. The chord of $`(4,1)`$
  behaves the same way, with $`x_{01}^2`$ in place of $`x_{03}^2`$.
- So the rotation is switched off at those chords:
  $`\nu(b)=\nu_0\min\big(1,(d_c/\delta_c)^2\big)`$, with $`d_c`$ the
  distance to the two chords (`timelike_rotation`).
  - The chords are chords of the pinch sphere: it meets them exactly at
    their ends, the special base points $`(T,y_4)`$, $`(1,0)`$ and
    $`(0,0)`$. So the pinch stays resolved elsewhere, with separation
    $`2\nu(b)`$, which tends to 0 at all three.
  - In fact $`f_{34}=(1-T)|y-y_c(\beta)|^2`$ and
    $`f_{41}=T|y-y_{c,41}(\beta)|^2`$ are perfect squares, so
    $`\alpha_4-\alpha_3=(1-T)|y-y_c(\beta)|^2/((\beta-T)(1-\beta))`$.
    The slope the slice needs near the chords is of order
    $`\nu_0d_c/\delta_c^2`$; this needs $`\nu_0r\ll\delta_c`$.
- With $`\nu(b)`$, on 20 000 slices each over the whole base, within
  5 % of the pinch sphere, and within $`10^{-5}`$ to $`10^{-1}`$ of the
  chords ($`T=0.3,0.727,0.9`$), the slope is at most 0.25 for
  $`\delta_c=0.1`$ and at most 0.07 for $`\delta_c=0.2`$
  ($`\nu_0=0.05`$).

*A uniform mass* (`timelike_chord_coincidences` and the `mass2` argument of
the slice functions).

- *The algebra.* Give all four propagators the mass $`M`$, with the sign of
  these documents, $`x_{0i}^2-M^2`$. At $`\nu=0`$ the real-part separations
  of the chord pairs are then exactly

  ```math
  (\beta-T)(1-\beta)\,\Delta_{34}=(1-T)\big(|y-y_c|^2+M^2\big),\qquad
  \beta(\beta-T)\,\Delta_{41}=T\big(|y-y_c'|^2+M^2\big).
  ```

  So the mass lifts both chord coincidences by $`M^2`$. With a constant
  rotation they come back only if $`M^2<\nu^2T(1-T)/(1-\nu^2)`$.
- *The pinch persists.* The pinch of $`x_{01}^2`$ and $`x_{03}^2`$ is still
  there, on $`\rho=\beta(1-\beta)-M^2`$. It is the support of the
  $`s`$-channel cut, which a mass removes only above threshold
  ($`4M^2>s`$). The rotation still separates it, by $`2\nu`$.
- *The check.* The predictions were fixed before it was run: $`T=0.727`$,
  96 rays per chord section, 40 000 base points with 40 % near the
  special base points.

  | Mass and rotation | Wrong-order coincidences | Largest slope |
  | --- | --- | --- |
  | $`M=0`$, $`\nu=0.05`$ | 376 | 437 |
  | $`M^2=10^{-3}`$, $`\nu=0.05`$ (below the threshold 0.071) | none | 0.88 |
  | $`M^2=10^{-3}`$, $`\nu=0.1`$ (above it) | 188 | 1319 |
- *Uniform in $`M`$.* Along $`\nu=\kappa M`$ with $`\kappa=1.58`$, the slope
  stays bounded as $`M\to0`$: 0.89, 0.98, 0.99 at
  $`M^2=10^{-3},10^{-5},10^{-7}`$, with no coincidence. The worst point
  tends to the base point of $`L_4`$.
- *What this changes.* With a uniform mass the rotation need not be switched
  off at the chords, so the special base points leave the construction. At
  fixed $`M>0`$ there are also no permanent pinches on the real domain: the
  edges and cusps lie off the mass shells. The price is the limit
  $`M\to0`$, in which the rotation shrinks with the mass. So this trades the
  special base points for a uniform limit.
  - At the level of integrals that limit is controlled by the Mellin–Barnes
    lemma of GATE_6_BOUNDS section 4: the $`\log^2M^2`$ coefficient is half
    the double pole.
  - As chains, the natural statement is the second difference under
    $`M^2\to e^{2\pi i}M^2`$. Not done.
- *A real mass confined to a region does not help.* A light one moves the
  support of the cut by $`O(M^2/s)`$. A heavy one ($`M^2\ge s/4`$) removes the
  $`s`$-channel cut and changes the integral. A region-dependent
  *imaginary* term is what the rotation already is, $`-2\nu(b)\rho`$, added
  by moving the contour, so the integral does not change.

*The null field.*

- *Simple bump fields fail.* A first four-dimensional check
  (`contour_homology.timelike_homotopy_survey`) used bumps of sign
  $`\sigma_i`$ at the zeros, of amplitude $`2|m_i|`$ where the rotation
  leaves $`m_i<0`$, plus $`h_0\tanh(\text{gap}/w)`$. The settings were
  $`\nu_0=h_0=10^{-6}`$ and $`\delta_c=0.2`$; it took points of the
  cones and followed the zero of the real part along $`p_1`$ for 11
  values of $`t`$. Failures:
  - near the pinch sphere (927 points) and at generic points (781):
    none;
  - near the chords (1 000 points): one;
  - near the special base points (993 points): 34, at $`t\approx1`$.
    These are where the lines $`L_{12}`$, $`L_3`$, $`L_4`$ meet the
    base; the cusps lie on them, and the pinch sphere meets the chords
    there.

  A variant that brings in the $`h_0`$ part as the rotation switches off
  (`variant="phased"`) has no failure near the special base points or
  the sphere, but 59 near the chords. Both failures are failures of the
  end chain itself, at $`t\approx1`$.
- *The slice conditions.* They are one-sided bounds on $`h`$ at the
  zeros:
  - $`h(r_i)>\ell_i=-m_i+\tau_i`$ where the sign must be positive;
  - $`h(r_k)<u_k=m_k-\tau_k`$ where it must be negative;
  - $`\tau_i=h_0\tanh(\text{gap}_i/w)+\max(m_i,0)/2`$ is a strictness
    margin.

  With the first term of $`\tau`$ alone, $`\tau`$ vanishes wherever the
  real parts of two opposite zeros coincide. Near the pinch sphere that
  happens on $`\rho=\beta(1-\beta)/(1-\nu^2)`$, where the rotation alone
  separates the zeros of $`x_{01}^2`$ and $`x_{03}^2`$. There the
  envelope below sits on the constraint, the end chain's imaginary part
  at the zero is exactly 0, and the end chain touches the polar divisor
  on a set of codimension 2. The second term keeps it strict:
  $`E_i\le-|a_i|m_i/2<0`$ (`timelike_slice_envelope`, tested; a review
  found $`-0.5`$ exactly in four dimensions). For a pair with both
  margins positive it adds no slope. Next to the chords the pair has
  $`m_4<0<m_3`$; there the term adds about $`m_3/|r_3-r_4|`$ to the
  slope, which does not vanish on the chord and depends on the direction
  of approach.
- *An envelope.* A function with Lipschitz constant $`L`$ meets the
  conditions exactly when $`\ell_i-u_k<L|r_i-r_k|`$ for every such pair.
  One such function is the McShane envelope
  $`h=\max_i(\ell_i-L|\alpha-r_i|)`$ over the lower bounds
  ($`\min_k(u_k+L|\alpha-r_k|)`$ if there are none). Here
  $`L(b)=\max\big(2h_0/w,\ \max_{\text{pairs}}2(\ell_i-u_k)/|r_i-r_k|\big)`$,
  and $`h`$ is clipped to $`\pm(h_0+\max_i|m_i|)`$.
  - It is admissible on every slice where $`L`$ is finite.
  - It is *not* continuous in the base (a review). For $`T<\beta<1`$
    the only lower bound is that of $`x_{03}^2`$, with
    $`\ell_3\approx-m_3/2`$ and $`m_3=2\nu\rho/(1-\beta)`$. So $`h\to-\infty`$
    at every $`\alpha`$ as $`\beta\to1^-`$ (about $`-800`$ at
    $`1-\beta=10^{-10}`$), while $`h=O(h_0)`$ for $`\beta\ge1`$.
  - The clip level jumps on the hyperplanes $`a_i=0`$; $`L`$ jumps across
    $`a_4=0`$ and on the planes over the chords; and $`|h|`$ grows like
    $`\nu_0\rho`$.
  - A continuous choice is the median clamp
    $`h=c\cdot\max(\mathrm{Env}_{\rm low},\min(0,\mathrm{Env}_{\rm up}))`$.
    It is admissible since $`\mathrm{Env}_{\rm low}\le\mathrm{Env}_{\rm up}`$,
    and it stays bounded where the lower bounds run away. It still needs
    $`L`$ continuous: extended to $`a_4=0`$ by its limit
    $`2(\operatorname{Im}C_4)^+/|\operatorname{Re}C_4|`$, and smoothed at
    the chord planes. Lemma H6′ below gives such a field. It takes the slope and the strictness from the
    slacks of the opposite pairs, so no smoothing and no cap are needed.
  - Near $`a_4=0`$, wherever $`\operatorname{Im}C_4>0`$, every admissible
    $`h`$ grows linearly along $`p_1`$, since $`h(r_4)`$ must exceed
    $`\operatorname{Im}C_4/|a_4|`$ at $`r_4\approx|\operatorname{Re}C_4|/|a_4|`$.
- *The homotopy with the envelope.* With the envelope as defined
  (`variant="envelope"`), times the cusp cutoff $`\min(1,d/\delta_1)`$,
  the four-dimensional survey (seeds 31, 1, 2; 250 base points per
  family) finds no zero on the wrong side on 11 149 converged probes:
  2 785 near the pinch sphere, 2 994 near the chords, 2 962 near the
  special base points and 2 408 generic. About 2 % of the probes did not
  converge and are not counted. The smallest relative margin is
  $`4\times10^{-6}`$ (near the chords), and 0.05 near the pinch sphere.
  A review's independent search found no zero either, on 10 320 probes
  (Newton along the gradient of the real part, then ascent of the
  imaginary part on its zero set, including the coincidence surface,
  the hyperplanes $`a_i=0`$ and the special points down to $`10^{-7}`$).
  It found none on 3 715 probes with the median clamp.
- *The cusp cutoff is necessary* (checked numerically). Near $`x_3`$ on
  $`L_3`$, without the cutoff, the envelope is pulled to about $`-h_0`$
  by zeros whose partner runs away. At 60 digits (`timelike_cusp_scan`)
  the imaginary part on the zero set of the real part then becomes
  positive:
  - near $`x_3`$: $`+2.6\times10^{-7}`$ of its scale, at
    $`\lambda=-10^{-12}`$;
  - near $`x_2`$ along $`L_{12}`$: $`+4.4\times10^{-7}`$, at
    $`\lambda=10^{-13}`$ (a review's grid did not reproduce this one,
    but found $`+3.9\times10^{-6}`$ near $`x_3`$).

  So the displaced invariant changes sign along the zero set of its real
  part, which implies a zero nearby (not located, unlike the spacelike
  case). With the cutoff the imaginary part is minus its scale at all
  4 341 points near the four cusps.

**Lemma H6 (the timelike homotopy, reduced).**

*Setting.* Let $`W=\nu(b)\,y+h\,p_1`$ be the timelike end field, with
$`y`$ the transverse part in the frame of $`x_2`$ and $`h=c(x)\,\mathrm{Env}`$
an admissible envelope times the cusp cutoff. Put
$`\bar K=\sigma^2|V^2|+2\sigma|V\cdot W|+2\nu^2\rho`$, and let
$`Z_i=\{a_i\ne0,\ |X_i+\nu^2\rho|\le\bar K\}`$ minus the edges: the only
points where the real part can vanish.

*Hypotheses.* On $`Z_i`$:

- $`b_i=-\sigma V\cdot(x-x_i)>0`$. Proposition 6(1) of GATE_6_CONTOUR
  gives $`b_i\ge0`$ where $`|x_{0i}^2|\le\delta_0`$, with equality on the
  flat triangles of the active frames, so $`Z_i`$ must avoid those
  triangles.
- $`\tau_i^{\rm eff}=c\,\tau_i+(1-c)\,m_i>0`$, with $`c`$ taken at the
  zero $`r_i`$. This is not automatic where $`m_i<0`$ and $`c\to0`$; it
  holds for the default parameters because $`\nu_0\le h_0`$.
- (M$`_T`$) $`L_h\bar K<2b_i+|a_i|\tau_i^{\rm eff}`$, with $`L_h`$ the
  Lipschitz constant of $`h`$ on the segment from $`x`$ to $`r_i`$.

*Conclusion.* The straight homotopy from the shrunk contour to $`x+iW`$
has no zero on $`Z_i`$ for $`0\le t<1`$.

On $`a_i=0`$ the imaginary part is
$`-2(1-t)b_i+t\operatorname{Im}C_i`$, which is negative for $`i\le3`$.
For $`i=4`$ it needs a separate bound: there the real part vanishes only
within $`O(\sqrt{(1-t)\bar K})`$ of $`L_4`$, where
$`|\operatorname{Im}C_4|=O(\nu_0|y-y_4|^3/\delta_c^2)`$.

*Proof.*

1. Since $`y\perp p_1`$, the term $`\nu\,y\cdot(x-x_i)`$ is constant
   along a $`p_1`$-line. So the end chain's imaginary part
   $`E_i=2\nu\,y\cdot(x-x_i)+h\,a_i=-|a_i|(m_i+\sigma_ih)`$ varies along
   the line only through $`h`$.
2. At the zero $`r_i`$ of its own real part, the envelope gives
   $`\sigma_ih(r_i)\ge c(-m_i+\tau_i)`$, so
   $`E_i(r_i)\le-|a_i|\tau_i^{\rm eff}`$.
3. $`W^2=-\nu^2\rho`$: the cross term $`2\nu h\,y\cdot p_1`$ and
   $`h^2p_1^2`$ vanish. So at a zero of the real part,
   $`X_i+\nu^2\rho=(1-t)K_T`$, where
   $`K_T=(1-t)\sigma^2V^2+2t\sigma V\cdot W+(1+t)\nu^2\rho`$ and
   $`|K_T|\le\bar K`$.
4. Hence the point lies within $`(1-t)\bar K/|a_i|`$ of $`r_i`$ on its
   line, and $`E_i\le-|a_i|\tau_i^{\rm eff}+(1-t)L_h\bar K`$.
5. Therefore
   $`\operatorname{Im}\le-2(1-t)b_i-t|a_i|\tau_i^{\rm eff}+t(1-t)L_h\bar K`$.
6. Finally, $`t(1-t)A<(1-t)B+tC`$ for $`0<t<1`$ whenever $`A<B+C`$ and
   $`B,C\ge0`$. The case $`t=0`$ is the contour. $`\blacksquare`$

Unlike Lemma H2, this uses the Lipschitz bound in place of the
wrong-side estimate of Lemma H1(3), and needs no case split.

*Numerically* (`timelike_margin_survey`, 1 500 base points per family,
on points of the cones $`X_i=0`$ within $`|x-c|\le7.5`$):

- no point has $`b_i\le0`$ off the edges;
- $`\tau^{\rm eff}>0`$, with $`\tau^{\rm eff}/\tau\ge2.4\times10^{-5}`$
  (smallest near the cusps);
- the ratio in (M$`_T`$) is at most $`4.3\times10^{-4}`$ at generic
  points, and at most $`7.5\times10^{-7}`$ near the pinch sphere, the
  chords, the special base points and the cusps.

These samples miss one region. Next to the null hyperplane $`a_3=0`$, on
the side $`\beta<1`$, the envelope as defined diverges, and (M$`_T`$)
fails: a review found a ratio of 6.5 with $`L_h=L`$ at
$`1-\beta=10^{-13}`$. No zero results there, because $`h`$ is then very
negative, which is the side the other cones need; but the lemma does not
cover it. Lemma H6′ below removes this gap. With its field, (M$`_T`$) holds next to all three
hyperplanes, on both sides (run 39, P1b). The present envelope fails there at 2 150 of 11 896 points,
more widely than the review recorded.

**Lemma H6′ (a continuous end field for a timelike diagonal).** Setting of Lemma H6: region $`(+,-)`$, the
end field $`W=\nu(b)\,y+h\,p_1`$, $`y`$ the transverse part in the frame of $`x_2`$ ($`\rho=|y|^2`$), $`\nu(b)`$
switched off at the chords. On the $`p_1`$-line through $`x`$ the base point $`b`$ is fixed. So $`\nu`$,
$`a_i=2p_1\cdot(x-x_i)`$ and the data below are constant along it, and $`h(x+sp_1)=c(x+sp_1)\,h_{\rm env}(s)`$. For
each $`i`$ with $`a_i\ne0`$ put, with $`s`$ the offset along $`p_1`$ from $`x`$,

```math
s_i=-\frac{X_i+\nu^2\rho}{a_i},\qquad \sigma_i=-\operatorname{sign}a_i,\qquad m_i=-\frac{2\nu\,y\cdot(x-x_i)}{|a_i|}.
```

Since $`W^2=-\nu^2\rho`$, $`h`$ does not move these zeros, and $`\operatorname{Im}Q_i=-|a_i|(m_i+\sigma_ih)`$ at
$`t=1`$. For $`i\le3`$, $`y\cdot(x-x_i)=-\rho`$, because $`x_1=x_2-p_1`$ and $`x_3=x_2+p_2`$. Hence
$`m_i=2\nu\rho/|a_i|\ge0`$.

A pair $`p=(z,u)`$ is *opposite* if $`\sigma_z=+1`$, $`\sigma_u=-1`$. Define

```math
L_0=\max\Big(\frac{2h_0}{w},\ \max_p\frac{2\,(-(m_z+m_u))^+}{|s_z-s_u|}\Big),\qquad
S_p=(m_z+m_u)+L_0|s_z-s_u|,\qquad \tau_i=\min\Big(h_0,\ \tfrac12\min_{p\ni i}S_p\Big).
```

These quantities are defined as follows:
- the pair term $`0/0`$ is 0;
- an empty minimum in $`\tau_i`$ gives $`h_0`$;
- $`\ell_z=-m_z+\tau_z`$ for $`\sigma_z=+1`$, and $`\upsilon_u=m_u-\tau_u`$ for $`\sigma_u=-1`$;
- $`\mathrm{Env}_\ell(s)=\max_z(\ell_z-L_0|s-s_z|)`$ and $`\mathrm{Env}_\upsilon(s)=\min_u(\upsilon_u+L_0|s-s_u|)`$,
  with an empty max $`-\infty`$ and an empty min $`+\infty`$.

Then

```math
h_{\rm env}(s)=\max\big(\mathrm{Env}_\ell(s),\ \min(0,\mathrm{Env}_\upsilon(s))\big),\qquad h=c\,h_{\rm env},
```

with $`c`$ the cusp cutoff of Lemma H6. At $`a_i=0`$ the zero $`i`$ is absent, and $`L_0`$ also contains the limit
term $`2\,(2\nu\,y\cdot(x-x_i))^+/|X_i+\nu^2\rho|`$. That term is 0 for $`i\le3`$.

**Lemma C′ (opposite zeros are separated).** Let $`D=s>0`$ (region $`(+,-)`$) and
$`\nu(b)=\nu_0\min\big(1,(d_c/\delta_c)^2\big)`$, and assume $`\nu_0(|y_4|+\delta_c)<\delta_c`$. Then at every base point
with $`\rho>0`$ off the chords, two opposite zeros whose real parts coincide have $`m_z+m_u>0`$. The base point of
$`L_4`$ is $`(\beta_4,y_4)`$, and the chords are $`y_c(\beta)=(1-\beta)y_4/(1-\beta_4)`$ on $`[\beta_4,1]`$ and
$`y_c'(\beta)=\beta y_4/\beta_4`$ on $`[0,\beta_4]`$.

*Proof.* Write $`x-x_i=Ap_1+Bp_2+w`$ with $`w`$ transverse. Then $`X_i=ABD-|w|^2`$ and $`a_i=BD`$, and the edges
are null, $`p_3^2=p_4^2=0`$. This gives, exactly,

```math
D(\beta-\beta_4)(1-\beta)(s_4-s_3)=(1-\beta_4)\big(|y-y_c|^2-\nu^2|y|^2\big),\qquad
D\beta(\beta-\beta_4)(s_4-s_1)=\beta_4\big(|y-y_c'|^2-\nu^2|y|^2\big),
```

and the second with an added $`\beta(\beta-\beta_4)X_{24}/\beta_4`$ for $`s_4-s_2`$. That term is positive on
$`(0,\beta_4)`$, since $`X_{24}=t<0`$. The remainders are $`(1-\beta)(\beta-\beta_4)p_3^2/(1-\beta_4)`$ and a
multiple of $`p_4^2`$.

The opposite pairs are:
- $`(3,4)`$ on $`(\beta_4,1)`$;
- $`(4,1)`$ and $`(4,2)`$ on $`(0,\beta_4)`$;
- $`(3,1)`$ and $`(3,2)`$ on $`(0,1)`$.

The pairs $`(3,1)`$ and $`(3,2)`$ have $`m_z+m_u>0`$ whenever $`\nu\rho>0`$.

For $`(3,4)`$, a coincidence needs $`|y-y_c|=\nu|y|\le\nu_0|y|`$. Since $`|y_c|\le|y_4|`$, that gives
$`|y|\le|y_4|/(1-\nu_0)`$. The point $`(\beta,y_c(\beta))`$ lies on the chord, and the module's $`d_c`$ is the
Euclidean distance in $`(\beta,y)`$ to the chord segments. So $`d_c\le|y-y_c|\le\nu_0|y_4|/(1-\nu_0)<\delta_c`$, and
so $`\nu\le\nu_0|y-y_c|^2/\delta_c^2`$. If $`y\ne y_c`$, then $`|y-y_c|=\nu|y|\le\nu_0|y-y_c|^2|y|/\delta_c^2`$ gives
$`|y|\,|y-y_c|\ge\delta_c^2/\nu_0`$; with $`|y-y_c|\le\nu_0|y|`$ this gives $`|y|\ge\delta_c/\nu_0`$, which contradicts
the bound on $`|y|`$. So $`y=y_c`$, on the chord.

The pairs $`(4,1)`$ and $`(4,2)`$ work the same way. For $`(4,2)`$ the inequality is strict, so there is no
coincidence even on the chord. $`\blacksquare`$

(The condition holds with a wide margin for the constants used: $`\nu_0=10^{-6}`$, $`\delta_c=0.2`$, and $`|y_4|=0.891`$
in run 39's square ($`|y_4|^2=D\beta_4(1-\beta_4)`$), so $`\nu_0(|y_4|+\delta_c)\approx1.1\cdot10^{-6}`$.
An internal review checked the separations numerically on 200 000 bases, 70 % within $`10^{-9}`$ to $`10^{-1}`$ of the chords:
no wrong sign beyond roundoff.
At $`\rho=0`$, $`0<\beta<1`$, the zeros 2 and 3 coincide with $`m_2+m_3=0`$. That is on the edge $`(2,3)`$.)

*Claims.* At base points with $`\rho>0`$ off the chords, under the hypothesis of Lemma C′:
1. *Admissible and strict for $`h_{\rm env}`$.* $`L_0<\infty`$, $`\tau_i>0`$ for every zero, and
   $`\sigma_ih_{\rm env}(s_i)\ge-m_i+\tau_i`$.
2. *Lipschitz.* $`h_{\rm env}`$ is $`L_0`$-Lipschitz on the line, and it is the clamp of 0 to
   $`[\mathrm{Env}_\ell,\mathrm{Env}_\upsilon]`$.
3. *Continuous.* $`x\mapsto h(x)`$ is continuous off the chords and off $`\rho=0`$, including across the hyperplanes
   $`a_i=0`$. (The null lines lie over these sets: $`L_{12}`$ and $`L_3`$ over $`\rho=0`$, $`L_4`$ over the chord
   endpoint $`(\beta_4,y_4)`$.)
4. *No cap.* Next to a hyperplane $`a_i=0`$, the zero $`i`$ drops out of $`h_{\rm env}(s)`$ at each fixed $`s`$
   (pointwise, not uniformly in $`s`$), so $`L_0`$ and $`h_{\rm env}(s)`$ stay bounded there. The present envelope
   is clipped at $`h_0+\max|m|`$, which diverges there, and its (M$`_T`$) fails (run 39, P1b).
5. *With the cutoff.* For $`h=c\,h_{\rm env}`$ the margin at a zero is at least $`\tau_{\rm eff}=c\,\tau_i+(1-c)\,m_i`$,
   the quantity in Lemma H6. For $`i\le3`$ it is at least $`c\,\tau_i>0`$. For $`i=4`$ with $`m_4<0`$ its
   positivity stays a hypothesis of Lemma H6.

*Proof.*
1. If $`m_z+m_u<0`$, then $`L_0|s_z-s_u|\ge2|m_z+m_u|`$, so $`S_p\ge|m_z+m_u|>0`$. If $`m_z+m_u\ge0`$, then
   $`S_p\ge m_z+m_u+L_0|s_z-s_u|`$, which is positive unless both terms vanish. By Lemma C′ they do not vanish
   together. So $`\tau_i>0`$.

   *Feasibility.* $`\ell_z-\upsilon_u=-(m_z+m_u)+\tau_z+\tau_u\le-(m_z+m_u)+S_p=L_0|s_z-s_u|`$. So, by the triangle
   inequality, $`\ell_z-L_0|s-s_z|\le\upsilon_u+L_0|s-s_u|`$ for every $`s`$. Hence
   $`\mathrm{Env}_\ell\le\mathrm{Env}_\upsilon`$.

   At a zero with $`\sigma_z=+1`$, $`h_{\rm env}\ge\mathrm{Env}_\ell\ge\ell_z`$. At one with $`\sigma_u=-1`$,
   $`h_{\rm env}\le\max(\mathrm{Env}_\ell,\mathrm{Env}_\upsilon)=\mathrm{Env}_\upsilon\le\upsilon_u`$.
2. A max or min of $`L_0`$-Lipschitz functions and a constant is $`L_0`$-Lipschitz. Since
   $`\mathrm{Env}_\ell\le\mathrm{Env}_\upsilon`$, the formula is the clamp.
3. On an open set where the zeros present and their signs do not change, every quantity is a finite max or min of
   functions continuous in $`x`$.
   - The only possible exception is a pair term of $`L_0`$ at $`s_z=s_u`$. There, by Lemma C′,
     $`-(m_z+m_u)<0`$, so the term vanishes on a neighbourhood.
   - The signs change only across $`a_i=0`$. Consider $`a_i\to0`$ with $`X_i+\nu^2\rho\ne0`$:
     - $`|s_i|\to\infty`$, and $`m_i|a_i|\to-2\nu\,y\cdot(x-x_i)`$, from both sides.
     - If $`i`$ has opposite partners, each pair term with $`i`$ tends to
       $`2(2\nu\,y\cdot(x-x_i))^+/|X_i+\nu^2\rho|`$, the value at $`a_i=0`$. So $`L_0`$ is continuous.
       Then $`S_p\to+\infty`$ for $`p\ni i`$, because $`L_0\ge2h_0/w>0`$ and $`L_0`$ is at least twice the limit
       ratio. So $`i`$ drops out of the other $`\tau`$'s.
     - The term of $`i`$ in $`\mathrm{Env}_\ell`$ or $`\mathrm{Env}_\upsilon`$ is
       $`\big(\pm2\nu\,y\cdot(x-x_i)-L_0|X_i+\nu^2\rho|\big)/|a_i|+O(1)`$. By the same inequality it tends to
       $`-\infty`$ in the max and to $`+\infty`$ in the min.
     - *No partner.* This happens for $`\beta<0`$, where every $`\sigma=+1`$, and for $`\beta>1`$, where every
       $`\sigma=-1`$. A zero without a partner is one of $`i\le3`$, because zero 4 has partners on both sides of
       $`a_4=0`$: there $`a_1=a_2=D\beta_4>0`$ and $`a_3=D(\beta_4-1)<0`$. For $`i\le3`$, $`m_i\ge0`$, so the term
       $`\mp m_i\pm\tau_i-L_0|s-s_i|`$ goes to the correct infinity for every $`L_0>0`$. The limit term is
       $`(-2\nu\rho)^+=0`$, so $`L_0`$ is continuous.

     Hence $`h_{\rm env}`$ has the same limit from both sides, the one without $`i`$.
   - $`X_i+\nu^2\rho=0=a_i`$ is exactly a null line:
     - for $`i\le3`$, $`a_i=0`$ gives $`X_i=-\rho`$, so $`\rho=0`$;
     - for $`i=4`$ it gives $`|y-y_4|=\nu|y|`$, which forces $`y=y_4`$ by the argument of Lemma C′.
   - $`\nu(b)`$ and $`c`$ are continuous.
4. This is the drop-out in 3.
5. $`\sigma_ic\,h_{\rm env}(s_i)\ge c(-m_i+\tau_i)`$ by 1, so $`m_i+\sigma_ih\ge c\,\tau_i+(1-c)m_i`$. For $`i\le3`$,
   $`m_i\ge0`$. $`\blacksquare`$

*Numerically.* Run 39's criteria were fixed before the run, and failures are kept.
- *P1.* Lemma H6's hypotheses hold at all 51 745 points of nine families.
  - P1 checks the actual margin $`m_i+\sigma_ic\,h_{\rm env}(s_i)`$, which is at least Lemma H6's
    $`\tau_{\rm eff}`$. The internal review recomputed $`\tau_{\rm eff}`$ on six families and found it positive at
    every point.
  - The smallest margins, $`5\cdot10^{-17}`$ at the cusps and $`9\cdot10^{-18}`$ at $`a_4`$, are $`c\,\tau`$ with
    $`c\approx10^{-5}`$ next to a cusp. They are a genuine degeneration, not roundoff.
  - P1 does not discriminate: the present envelope passes it too. Its hyperplane families sit next to the null
    lines, and it samples $`X_i=0`$ only.
- *P1b* was registered after P1. At 11 896 generic points next to the three hyperplanes, on both sides, the largest
  (M$`_T`$) ratio is $`4.9\cdot10^{-10}`$. The present envelope fails at 2 150 of them, with ratios up to 2 255.
  P1b tests the three cones other than the one whose $`a_i`$ vanishes. That cone's point lies far out along $`p_1`$.
- *P2.* No jump across the hyperplanes or at generic points. The present envelope jumps at $`a_3=0`$ on all 300
  points.
- *P3.* No wrong sign along the homotopy at 5 886 converged points. P3 failed its convergence rule next to the
  hyperplanes and far out, with the same counts for the present envelope. That suggests Newton's method is the
  cause, not the field; it is an inference.
- *P3b* (registered after P3) reruns those cases, locating every zero of the real part on the line by sign
  changes and bisection. On all eight families (1 870 cases, including those next to $`a_1=0`$,
  $`a_2=0`$, $`a_3=0`$ and $`a_4=0`$, and 813 far out; 21 119 zeros) it finds no wrong sign and no time
  without a zero. The smallest scaled margin, $`9\cdot10^{-14}`$, is at points sampled down to $`10^{-13}`$
  from a hyperplane; far out it is $`1.2\cdot10^{-4}`$. So P3's failures were Newton's, as inferred.
- *Near the plane $`\rho=0`$* (post hoc, the internal review's own check: $`0.05<\beta<0.95`$, $`|y|`$ from
  $`10^{-8}`$ to $`10^{-1}`$). The strictness $`\tau_{2,3}`$ is $`O(\rho)`$ there. Lemma H6's hypotheses hold on 11 756
  points: largest ratio $`9\cdot10^{-11}`$.

*What it does not settle.*
- Lemma H6's other hypotheses are checked, not proved:
  - $`b_i>0`$;
  - (M$`_T`$) with constants;
  - $`\tau_{\rm eff}>0`$ for $`i=4`$ near the cusps;
  - the separate bound at $`a_4=0`$ for $`i=4`$.
- The far zone $`|y|\gtrsim\sqrt{\delta_0}/\nu_0`$. P1's far family reaches $`|x|\sim10^3`$ only.
- Next to $`a_4=0`$, $`h_{\rm env}(r_4)\ge-m_4`$ grows without bound: the field grows linearly along $`p_1`$, and the
  side at infinity is not treated.
- $`h`$ is Lipschitz, with kinks. The regularity that the Stokes step needs is not stated.
- Tubes are needed at the chords and at the edges. At the edge $`(2,3)`$ the strictness is $`O(\rho)`$, and the
  coinciding zero lies on the edge.
- Not done:
  - the Stokes step;
  - integrability;
  - $`\varepsilon\to0`$;
  - $`D=4+2\eta`$;
  - the closing over a complex base;
  - the massive route.
- The region $`(-,+)`$. Lemma C′ uses $`D=s>0`$ and $`X_{24}=t<0`$, which are facts of $`(+,-)`$. The transfer goes
  through the relabelling of Lemma MP below.
- The module still implements the present envelope (`timelike_slice_envelope`, `timelike_margin_survey`,
  `timelike_homotopy_survey`).

*In the repository* (`geocusp.timelike_end_field`, `tests/test_timelike_end_field.py`). The tests cover:
- Lemma C′'s identities, and no coincidence next to the chords;
- the field's admissibility and ordering;
- no jump at the three hyperplanes;
- the no-partner limit at $`\beta=1`$;
- Lemma H6's conditions next to the hyperplanes;
- $`h=c\,h_{\rm env}`$ along $`p_1`$.

The present envelope is kept as the negative control: it jumps at $`a_3=0`$, and its (M$`_T`$) fails there.
The surveys of `contour_homology` still use the present envelope.

Reviewed internally twice, with corrections. The no-partner case and the restriction to $`\rho>0`$ were added;
the cutoff was made explicit (claim 5); the hypothesis that opposite zeros are separated was turned into Lemma
C′ with a proof; and three wrong counts in the first draft's numerics were corrected.

**Lemma TR (a rotation of the base that separates the timelike pinch and keeps the edges).** Region $`(+,-)`$:
$`x_{13}^2=1`$, $`x_{24}^2=-T`$, $`0<T<1`$, $`x_0=x_2+\alpha p_1+\beta p_2+y`$ with $`y\in\mathbb R^n`$ transverse (the
extra dimensions included), $`y_4`$ the transverse part of $`x_4-x_2`$, $`|y_4|^2=T(1-T)`$. On the $`\alpha`$-line over
$`b=(\beta,y)`$ write $`x_{0i}^2=a_i\alpha+C_i`$, and $`f_{ij}=a_iC_j-a_jC_i`$, so that the zeros of $`x_{0i}^2`$ and
$`x_{0j}^2`$ coincide exactly when $`f_{ij}=0`$. With the displacement, $`C_i\to C_i-i\varepsilon`$. A pair is *opposite* if
$`a_ia_j<0`$ at the real point: its zeros must stay on opposite sides of the $`\alpha`$ contour. Put $`q=b-(\tfrac12,0)`$.

*The marked points of the pinch.* Over real $`b`$ the opposite zeros of $`x_{01}^2`$ and $`x_{03}^2`$ coincide on the sphere
$`|q|=\tfrac12`$, the image of the two-sphere $`x_{01}^2=x_{03}^2=0`$. In the rest frame of $`x_3-x_1`$ that two-sphere lies at
the middle time, so on it $`x_{02}^2=-|x_0-x_2|^2`$ and $`x_{04}^2=-|x_0-x_4|^2`$. Hence:
- it contains $`x_2`$ and $`x_4`$, and nothing else vanishes on it except at those two points;
- its image contains the three points $`b_1=(0,0)`$, $`b_3=(1,0)`$, $`b_4=(T,y_4)`$, over which the lines $`L_{12}`$, $`L_3`$,
  $`L_4`$ lie. $`b_1`$ and $`b_4`$ are the images of $`x_2`$ and $`x_4`$. $`b_3`$ is the image of $`x_3-p_1`$, the antipode of
  $`x_2`$, where $`x_{02}^2=-1`$ and $`x_{04}^2=T-1`$ do not vanish. $`b_3`$ matters because $`x_3`$ itself lies over it;
- so the pinch cannot be cut out separately from the cusps at $`x_2`$ and $`x_4`$.

*The field.* Let $`h_1,h_3,h_4\in[0,1]`$ be smooth functions of $`b`$ with compact support (the cut-off included), and

```math
W(b)=h_1(b)\,(b-b_1)+h_3(b)\,(b-b_3)+h_4(b)\,(b-b_4),
```

- (a) $`h_1=0`$ for $`\beta`$ near $`T`$ and above; $`h_3=0`$ for $`\beta`$ near $`T`$ and below; $`h_4=0`$ for $`\beta`$ near 0
  and near 1;
- (b) $`h_1+h_3+h_4\le1`$, and it is positive on $`|q|=\tfrac12`$ off the three points;
- (c) $`h_4=0`$ for $`|y|\le r_1`$, for some $`r_1>0`$.

Such functions exist for every $`T`$: `timelike_base_field.base_field` is one choice, with
$`r_1=\tfrac14\min\sqrt{\beta(1-\beta)}`$ over $`[\tfrac34T,\,T+\tfrac14(1-T)]`$. Put $`\nu_0=r_1/(r_1+|y_4|)`$.

*Statement.* Let $`0<\beta<1`$, $`\varepsilon\ge0`$ and $`0<\nu<\nu_0`$, and take the base point $`b+i\nu W(b)`$.
1. For every opposite pair $`f_{ij}-i\varepsilon(a_i-a_j)\ne0`$, except for $`\varepsilon=0`$ on the pair's own edge:
   - $`(2,3)`$: $`y=0`$, the image of the edge $`(2,3)`$;
   - $`(1,4)`$: $`y=\beta y_4/T`$, the edge $`(4,1)`$;
   - $`(3,4)`$: $`y=(1-\beta)y_4/(1-T)`$, the edge $`(3,4)`$.

   The pair $`(1,3)`$ meets only at the marked point $`b_4`$, where two edges end, and $`(2,4)`$, opposite for
   $`0<\beta<T`$, never does.
2. $`a_i(b+i\nu W)=0`$ only on the real planes $`\beta=0`$ ($`i=1,2`$), $`\beta=T`$ ($`i=4`$), $`\beta=1`$ ($`i=3`$), as at
   $`\nu=0`$, and $`W`$ is tangent to those planes. So the opposite pairs do not change with $`\nu`$. On those planes
   $`C_i\ne0`$ off $`b_1`$, $`b_4`$, $`b_3`$ respectively.
3. Quantitatively, with every pair on the range where it is opposite:
   - at $`\varepsilon=0`$, $`|f_{14}|`$ and $`|f_{24}|`$ for $`\beta<T`$, and $`|f_{34}|`$ for $`\beta>T`$, are at least $`(1-\nu^2)`$ times their
     values at $`\nu=0`$, and $`|f_{23}|\ge(1-\nu^2/\nu_0^2)|y|^2`$;
   - on the sphere $`|\operatorname{Im}f_{13}|=2\nu\,q\cdot W=\nu\sum_kh_k|b-b_k|^2`$;
   - for $`\varepsilon>0`$, $`|f_{13}-i\varepsilon|\ge\varepsilon/\sqrt{1+\nu^2}`$ everywhere.
4. *The displacement in $`\alpha`$.* The lemma separates the opposite zeros from each other. It does not put them on the
   right sides of the real $`\alpha`$ line: over the rotated base each of the four zeros can be on the wrong side, on open sets (found
   numerically for `base_field`). What it gives is a bound. Let $`|W_\beta|\le3|a_i|`$ for every $`i`$ and $`\nu_0\le\tfrac15`$ (both true for `base_field`, by its
   cut-offs and $`r_1\le\tfrac14|y_4|`$), and $`0<\nu\le\nu_0/2`$. Then for $`\beta\ne T`$, off the edges and marked points, and for every $`\varepsilon\ge0`$, there is a
   bounded function $`h`$ of real $`\alpha`$ with Lipschitz constant $`6\nu/\nu_0`$ whose graph $`\alpha+ih(\alpha)`$ has the zeros with
   $`a_i>0`$ above it and those with $`a_i<0`$ below it.

*Proof.*
- *The pair functions* (exact):

  ```math
  f_{13}=\tfrac14-q^2,\quad f_{23}=-y^2,\quad f_{14}=-T\Big(y-\frac{\beta y_4}T\Big)^2,\quad
  f_{34}=(1-T)\Big(y-\frac{(1-\beta)y_4}{1-T}\Big)^2,\quad f_{24}=f_{14}-\beta(T-\beta).
  ```

  Squares are bilinear, so these continue to complex $`b`$.
- *The planes.* On $`\beta=0`$ only $`h_1`$ is non-zero, so $`W_\beta=h_1\beta=0`$; likewise on $`\beta=T`$ and $`\beta=1`$. For real
  $`b`$ off the plane, $`\operatorname{Re}(\beta+i\nu W_\beta)=\beta`$ is not 0, $`T`$ or 1. On $`\beta=0`$,
  $`C_1=C_2=-(1+i\nu h_1)^2y^2`$; the others are the same.
- *The edges $`(4,1)`$ and $`(3,4)`$.* For $`\beta<T`$, $`h_3=0`$. The linear form $`\delta(b)=y-\beta y_4/T`$ vanishes at $`b_1`$ and
  $`b_4`$, so $`\delta(W)=(h_1+h_4)\,\delta(b)`$ exactly, and
  $`f_{14}(b+i\nu W)=(1+i\nu(h_1+h_4))^2f_{14}(b)`$. Its real part has the sign of $`f_{14}(b)`$ and at least $`(1-\nu^2)`$ of its
  size, while the term in $`\varepsilon`$ is imaginary. For $`\beta>T`$ the same holds for $`f_{34}`$, with $`b_3`$ and $`b_4`$.
- *$`f_{24}`$ for $`0<\beta<T`$.* $`\operatorname{Re}\,(\beta+i\nu W_\beta)(T-\beta-i\nu W_\beta)=\beta(T-\beta)+\nu^2W_\beta^2>0`$. With the
  previous item $`-\operatorname{Re}f_{24}\ge(1-\nu^2)|f_{24}(b)|>0`$.
- *The edge $`(2,3)`$.* Where $`h_4=0`$, $`W_y=(h_1+h_3)y`$ and the argument is the same. Elsewhere $`|y|\ge r_1`$ and
  $`|W_y|\le|y|+|y_4|`$, so $`\nu|W_y|<|y|`$ for $`\nu<\nu_0`$, and $`\operatorname{Re}(y+i\nu W_y)^2=y^2-\nu^2W_y^2>0`$.
- *The pinch.* $`f_{13}-i\varepsilon=\tfrac14-q^2+\nu^2W^2-i(2\nu\,q\cdot W+\varepsilon)`$. If it vanishes, then
  $`q^2=\tfrac14+\nu^2W^2\ge\tfrac14`$. With $`q_k=b_k-(\tfrac12,0)`$, $`|q_k|=\tfrac12`$,

  ```math
  q\cdot W=\sum_kh_k\,(q^2-q\cdot q_k)\ge|q|\,(|q|-\tfrac12)\sum_kh_k\ge0 .
  ```

  So $`\varepsilon=0`$ and $`q\cdot W=0`$: each term with $`h_k\ne0`$ has $`q=q_k`$. If some $`h_k\ne0`$, then $`b=b_k`$, which has
  $`\beta\in\{0,T,1\}`$; $`\beta=0,1`$ are excluded, and at $`b_4`$, $`W=0`$. If all $`h_k=0`$, then $`W=0`$ and $`|q|=\tfrac12`$,
  against (b). So the only zero with $`0<\beta<1`$ is $`b_4`$, which lies on the edges $`(4,1)`$ and $`(3,4)`$.
- *The bound for $`\varepsilon>0`$.* Put $`A=\tfrac14-q^2+\nu^2W^2`$. If $`q\cdot W\ge0`$ the imaginary part is at least $`\varepsilon`$. Otherwise
  $`|q|<\tfrac12`$ and $`t=-q\cdot W\le|q|(\tfrac12-|q|)\le\tfrac12(\tfrac14-q^2)\le\tfrac12A`$, so
  $`|f_{13}-i\varepsilon|^2\ge4t^2+(\varepsilon-2\nu t)^2\ge\varepsilon^2/(1+\nu^2)`$.
- *Part 4.* For an opposite pair with $`a_i>0>a_j`$ the difference of the two zeros is
  $`\Delta=\alpha_i-\alpha_j=f_{ij}/(a_ia_j)`$, taken at the rotated point.
  - $`a_ia_j`$ is its real value times $`(1+i\nu W_\beta/a_i)(1+i\nu W_\beta/a_j)`$. The two arguments have opposite signs, so
    $`\arg`$ turns by at most $`\psi=\arctan3\nu`$.
  - $`f_{14}`$, $`f_{34}`$ and $`f_{23}`$ keep a real part of fixed sign, and turn by at most $`2\arctan\nu`$, $`2\arctan\nu`$ and
    $`2\arctan(\nu/\nu_0)`$; $`\Delta_{24}=\Delta_{14}+1`$. So for these pairs $`|\operatorname{Im}\Delta|\le\tan\Theta\,|\operatorname{Re}\Delta|`$ with
    $`\Theta=2\arctan(\nu/\nu_0)+\psi`$.
  - For $`(1,3)`$, $`-f_{13}=X+iY`$ with $`X=q^2-\tfrac14-\nu^2W^2`$ and $`Y=2\nu\,q\cdot W`$, and $`\Delta`$ is a positive number
    times $`(X+iY)e^{-i\varphi}`$, $`|\varphi|\le\psi`$. If $`Y\ge0`$ and $`\operatorname{Im}\Delta<0`$, then
    $`|\operatorname{Im}\Delta|\le\tan|\varphi|\,|\operatorname{Re}\Delta|`$. If $`Y<0`$, then $`X<0`$ and $`|Y|\le\nu|X|`$ (the bound on $`t`$ above), and
    $`|\operatorname{Im}\Delta|\le\tan(|\varphi|+\arctan\nu)|\operatorname{Re}\Delta|`$.
  - $`\varepsilon>0`$ adds $`i\varepsilon\kappa e^{-i\varphi}`$ to $`\Delta`$, with $`\kappa>0`$. Before the turn by $`-\varphi`$ this only
    raises the imaginary part and leaves the real part fixed. So where $`\operatorname{Im}\Delta`$ is still negative, the angle of
    $`\Delta`$ to the real axis, which is below $`90^\circ`$, has moved towards 0, and the ratio has not increased.
  - So whenever $`\operatorname{Im}\alpha_i<\operatorname{Im}\alpha_j`$, the slope $`(\operatorname{Im}\alpha_j-\operatorname{Im}\alpha_i)/|\operatorname{Re}\Delta|`$ is at most
    $`\tan\Theta`$. As $`\nu_0\le\tfrac15`$, $`\tan\Theta\le5.5\,\nu/\nu_0`$ for $`\nu\le\nu_0/2`$. Two points with the wrong order therefore
    never have the same real part. A function with Lipschitz constant $`6\nu/\nu_0`$ that meets these finitely many one-sided
    conditions strictly exists (McShane's envelope), and truncating it keeps it bounded. $`\blacksquare`$

*Corollary (weight 1, $`\varepsilon>0`$).* Let $`R`$ be the integral of $`\prod_i(x_{0i}^2-i\varepsilon)^{-1}`$ over real $`\alpha`$, in closed form by
residues. Over the rotated base $`R`$ means this closed form. For $`\nu\le\nu_0/2`$ it is the
integral along the displaced line of part 4. It is not the integral along the real line. Then $`\int R\,d\beta\,d^ny`$ over real $`b`$, $`0<\beta<1`$, equals the same integral over $`b+i\nu W(b)`$, for
$`0\le\nu<\nu_0`$.

*Proof.* On $`0<\beta<T`$, $`R=2\pi i\,\big(1/(f_{23}f_{24})-1/(f_{13}f_{14})\big)`$, and on $`T<\beta<1`$,
$`R=-2\pi i(1-\beta)^2/(f_{13}f_{23}f_{34})`$, with the $`f_{ij}`$ displaced. By the lemma both are holomorphic near the points
swept out. The denominators are also non-zero on the closed slabs and at $`\nu=0`$: for $`\varepsilon>0`$ each displaced $`f_{ij}`$ there has
either a real part of fixed sign or an imaginary part of the sign of its $`\varepsilon`$ term. Stokes' theorem on each slab leaves the faces over
$`\beta=0,T,1`$. There $`W_\beta=0`$, so $`d\beta`$ restricts to zero. $`W`$ has compact support, so nothing is left at infinity. With a measure $`m^{2\eta-1}dm`$, $`\eta>0`$, in the extra
dimensions the argument is the same, since $`m`$ is multiplied by $`1+i\nu\sum h_k\ne0`$. There is one more face, $`m=m_0\to0`$, and
the swept form on it is $`O(m_0^{2\eta})`$. The corollary uses $`W`$ only through its first derivatives. $`\blacksquare`$

*What this would replace.* The earlier candidate rotates $`y`$ alone and has to switch the rotation off at the edges,
because a constant one makes $`y-y_c`$ isotropic near an edge. Here each edge is a line through two of the three centres,
so the dilations map it to itself and scale the offset from it by a number. Nothing is switched off.
- *The gain.* The slope needed in $`\alpha`$ has a proved bound, uniform in the base up to the edges and marked points
  (part 4). For the earlier candidate, with the rotation switched off, a bounded slope was only observed on samples (above).
  With a constant rotation of $`y`$ alone it is unbounded.
- The field is smooth with compact support, so there is no side at infinity in $`y`$, and it acts on the extra dimensions as it
  stands.
- *At the marked points.* On the sphere the zeros of $`x_{01}^2`$ and $`x_{03}^2`$ are $`\nu`$ apart near $`b_1`$ and $`b_3`$, where the
  earlier separation vanishes. Near $`b_4`$ the separation is of the order of $`\nu|b-b_4|^2`$, as before: there nothing is gained.
- *What stays.* A displacement in $`\alpha`$ is still needed (part 4), for all four invariants and not only for $`x_{04}^2`$. (The
  first draft said that none was needed. Review 52 showed that this is false: along the real line, over the base rotated with $`\nu=\nu_0/2`$,
  the integral at $`\varepsilon=0.002`$ is off by 45 per cent at $`T=0.3`$ and 38 per cent at $`T=0.727`$.)

*What it does not do.* Parts 1 to 4 do not give a chain. Missing are the following; part 5 and Proposition TR below supply the first two and the homotopy from the
real domain, at $`\varepsilon>0`$:
- a choice of the function $`h`$ of part 4 that is continuous in the base, also next to the planes $`a_i=0`$, where zeros run to
  infinity;
- the chain itself. For $`T<\beta<1`$ one group is the zero of $`x_{03}^2`$. For $`0<\beta<T`$ the groups are $`\{1,2\}`$ and $`\{3,4\}`$, and
  $`z^p`$ has no monodromy round $`\{3,4\}`$ together, so the contour closes to a loop. The passage at $`\beta=T`$ for $`z^p`$,
  and the faces at $`\beta=0`$ and 1, where $`\{1,2\}`$ and $`\{3\}`$ run to infinity, are not written out;
- the lines $`L_{12}`$, $`L_3`$ and $`L_4`$. $`W=0`$ at the marked points, so at $`\varepsilon=0`$ the chain meets a cone along each whole
  line, and not only on the edges. $`b_1`$ lies under the whole edge $`(1,2)`$;
- the homotopy from $`\Sigma`$. Lemma H6 does not carry over: its proof uses that $`W`$ has no component along $`\beta`$;
- $`\varepsilon\to0`$, integrability near the edges and the marked points, the poles in $`\eta`$, the corollary for $`z^p`$, and the
  region $`(-,+)`$ through Lemma MP.

*Relation to the literature.* Contours built from dilations about the vertices, $`-\sum_jc_j(l-Q_j)`$ with non-negative
$`c_j`$, are the construction of Gong, Nagy and Soper (arXiv:0812.3686) for numerical one-loop
integrals (their eq. 23, which has two further terms along $`P+\bar P`$ that are not used here). What is used here is that
idea on the base of the $`\alpha`$-slices, with centres on the pinch sphere, chosen so that the edges are preserved. No novelty
is claimed.

*Checks* (criteria registered before each run).
- The pair functions, the invariants and the marked points, exactly (sympy).
- Parts 3 and 4 at 50 digits, from the propagators, at $`T=0.1,0.3,0.5,0.727,0.9`$ and $`\nu/\nu_0`$ up to 0.98 (up to $`\tfrac12`$ for part 4),
  about 1 900 base points per $`T`$ at distances down to $`10^{-12}`$ from the sphere, the marked points, the edges and the planes:
  no violation. The largest slope found is a fifth of the bound. With $`-W`$ the bounds for $`f_{13}`$ and part 4 fail; with the
  plain rotation of $`y`$ those for the edges and part 4 fail.
  - An earlier run in double precision used a smaller $`\nu_0`$ than the lemma's and skipped points closer than $`3\times10^{-6}`$ to
    an edge (review 52). It is replaced by this one.
- *The corollary, a test that can fail.* At $`\varepsilon=0.02`$, $`T=0.3`$ and 0.727, for two values of $`\nu`$ each, the two integrals agree to
  $`5\times10^{-8}`$ relative or better; the tolerance was $`10^{-4}`$.
- *Controls* at $`\varepsilon=0.002`$: the rotation with the wrong sign is off by 55 and 63 per cent, and rotating $`y`$ alone with
  $`\nu=0.5`$ by 38 and 31 per cent. With the right field the agreement there is $`1.5\times10^{-8}`$.

Reviewed internally twice, with corrections: the first draft said that no displacement in $`\alpha`$ is needed, and that the
separation improves at all three marked points. Both were wrong. Part 4 was added after the first review.

*In the repository*, `geocusp.timelike_base_field` and `tests/test_timelike_base_field.py`.

**Lemma TR, continued.** The notation is that of Lemma TR, with $`0<\nu\le\nu_0/2`$ and $`\Lambda=6\nu/\nu_0`$. $`\alpha_i`$ is the zero of $`x_{0i}^2-i\varepsilon`$ over
$`b+i\nu W(b)`$, now for all real $`\beta`$.

**Part 5 (a displacement continuous in the base).** Let $`\mathcal O_\varepsilon`$ be the set of all real $`b=(\beta,y)`$ if $`\varepsilon>0`$; if $`\varepsilon=0`$, those off the images of the four edges.
Put
```math
U=\min_{a_i>0}\big(\operatorname{Im}\alpha_i+\Lambda|\alpha-\operatorname{Re}\alpha_i|\big),\quad D=\max_{a_j<0}\big(\operatorname{Im}\alpha_j-\Lambda|\alpha-\operatorname{Re}\alpha_j|\big),\quad
g=\min\big(\tfrac14(U-D),g_0\big),\quad h=\min\big(\max(0,D+g),\,U-g\big),
```
with $`\min\emptyset=+\infty`$, $`\max\emptyset=-\infty`$ and any $`g_0>0`$. Then $`D<U`$, $`h`$ is continuous in $`(b,\alpha)`$ on $`\mathcal O_\varepsilon\times\mathbb R`$, also across $`\beta=0,T,1`$, and
the graph $`\alpha+ih`$ has every zero with $`a_i>0`$ strictly above it and every zero with $`a_i<0`$ strictly below it.

*Proof.* $`D<U`$ is part 4 where it applies: the slope between a pair in the wrong order is at most $`5.5\nu/\nu_0<\Lambda`$. Part 4 leaves out $`\beta=T`$, the edges and the marked points. At $`\beta=T`$
only the pairs (1,3) and (2,3) are opposite, and part 4's estimates for them do not use $`\beta\ne T`$. For $`\varepsilon>0`$ the slope bound is a closed condition and the zeros are continuous at the edges and
marked points, so it extends to them; $`D=U`$ would need two coinciding zeros, which part 1 excludes for $`\varepsilon>0`$. (For $`\beta<0`$ or $`\beta>1`$ all $`a_i`$ have one sign and one of $`U,D`$ is
infinite.) So $`g>0`$, $`D<h<U`$, and at $`\alpha=\operatorname{Re}\alpha_i`$ this is the separation. Off the planes the $`\alpha_i`$ are continuous in $`b`$, hence so are $`U`$, $`D`$ and $`h`$.
Near a plane one zero runs to infinity (at $`\beta=0`$ two, $`i=1,2`$). Only one $`h_k`$ is non-zero there, so with $`a=\beta-\beta_k`$ real and $`c=1+i\nu h_k`$ one has $`a_i(b+i\nu W)=ca`$ and
```math
\alpha_i=\frac{i\varepsilon}{ca}+\text{const}+\frac{c\,\rho_i}{a},\qquad \rho_i=|y-y_{(i)}|^2\ge0 .
```
The constant is real. So $`\operatorname{Im}\alpha_i=\big(\varepsilon/|c|^2+\nu h_k\rho_i\big)/a`$ has the sign of $`a`$, and $`\operatorname{Re}\alpha_i=\big(\nu h_k\varepsilon/|c|^2+\rho_i\big)/a+\text{const}`$ (up to the constant). For $`a\to0^+`$
the zero is in the upper group with $`\operatorname{Im}\alpha_i\ge0`$. On $`\mathcal O_\varepsilon`$ $`\varepsilon+\rho_i>0`$, so $`\operatorname{Im}\alpha_i+\Lambda|\alpha-\operatorname{Re}\alpha_i|\to+\infty`$ locally uniformly in
$`\alpha`$ and in $`b`$: it drops out of $`U`$. For $`a\to0^-`$ it drops out of $`D`$ in the same way. So $`U`$ and $`D`$ (as functions into $`[-\infty,\infty]`$) and $`h`$ are continuous
across the plane. On the plane itself $`x_{0i}^2-i\varepsilon`$ does not depend on $`\alpha`$ and has imaginary part $`-(2\nu h_k\rho_i+\varepsilon)<0`$, so the line does not meet that cone. $`h`$ is
also locally Lipschitz, with constant $`\Lambda`$ in $`\alpha`$, because $`D+g`$ and $`U-g`$ are convex combinations or shifts of $`U`$ and $`D`$. $`\blacksquare`$

(So the discontinuity of the first candidate's McShane envelope next to a null hyperplane is absent here. Where $`\varepsilon/\rho_i`$ is not small the reason is that a zero leaves on its own side. At
$`\varepsilon=0`$ it drops out for either sign, because $`\Lambda`$ exceeds its slope $`\nu h_k`$.)

**Proposition TR (the homotopy at $`\varepsilon>0`$).** Let $`\varepsilon>0`$. Let $`\chi(b)`$ be a cut-off equal to 1 on the support of $`W`$. The real domain is homotopic to $`G=\{(\alpha+i\chi h(b,\alpha),\,b+i\nu W(b))\}`$ in the complement of the four cones
$`x_{0i}^2=i\varepsilon`$, by a homotopy that is the identity outside a compact set. So for $`F=z^p`$ with $`|\operatorname{Re}p|<1`$ in $`D=4`$, and $`|\operatorname{Re}p|<1-2\eta`$ in $`D=4+2\eta`$, the integral of $`F(z)\,d^Dx_0/\prod_i(x_{0i}^2-i\varepsilon)`$ over the two is the same.
The same holds for a weight that continues holomorphically along the homotopy with $`|F|\le C(|z|^{p_0}+|z|^{-p_0})`$, $`p_0\ge0`$ in that range; for a weight singular at $`z=-1`$ on some sheet this must be checked. (The range of $`p`$ is that
of absolute convergence: near the light cone of $`x_i`$ at distance $`R`$ the tail is $`\int R^{-2+|\operatorname{Re}p|}dR`$.)

*Proof.*
- For $`\tau\in[0,1]`$ use $`\tau\nu`$ for $`\nu`$ and let $`h_\tau`$ be part 5's function with a fixed $`\Lambda=6\nu/\nu_0`$. The bound of part 4 increases with $`\nu`$, so $`D<U`$ at every $`\tau`$, and $`h_\tau`$ is
  continuous in $`(\tau,b,\alpha)`$. The graphs over $`b+i\tau\nu W(b)`$ avoid all four cones.
- At $`\tau=0`$ the zeros are $`\operatorname{Im}\alpha_i=\varepsilon/a_i`$, so 0 lies strictly between the groups. The set of admissible heights at each $`(b,\alpha)`$ is an interval, so
  $`\sigma h_0`$, $`0\le\sigma\le1`$, joins the real domain to the graph of $`h_0`$.
- *Compact support.* Use $`\chi h_\tau`$. (Without $`\chi`$ the support is not compact: $`h\to-g_0`$ on $`\alpha=\operatorname{Re}\alpha_1`$ as $`\beta\to\infty`$.) Where $`W=0`$ the zeros do not depend on $`\tau`$ and
  $`\operatorname{Im}\alpha_i=\varepsilon/a_i`$, so 0 and $`h_\tau`$ are both admissible, and so is $`\chi h_\tau`$. For $`b`$ in the compact support of $`\chi`$, $`h_\tau=0`$ wherever $`D\le-g_0`$ and
  $`U\ge g_0`$, that is for $`|\alpha|`$ large: zeros with bounded real part give bounded cones, and a zero that runs to infinity next to a plane has
  $`|\operatorname{Im}\alpha_i|\ge\varepsilon/(|c|^2|a|)\ge g_0`$ on its own side.
- The form is closed and holomorphic of top degree off the cones, and the homotopy avoids them, so Stokes gives the equality. In $`D=4+2\eta`$ the measure $`m^{2\eta-1}dm`$ adds the face
  $`m=m_0\to0`$, which is $`O(m_0^{2\eta})`$ for $`\eta>0`$. $`\blacksquare`$

*What this settles.* Of the list above: the choice of $`h`$, the chain with its passage at $`\beta=T`$ for $`z^p`$, the faces at $`\beta=0,1`$ (there are none, because the chain is over all real $`\beta`$), and
the homotopy from the real domain, all at $`\varepsilon>0`$.

*What stays open.* $`\varepsilon\to0`$: integrability near the edges and along the lines $`L_{12}`$, $`L_3`$, $`L_4`$, where the chain meets a cone at $`\varepsilon=0`$; the poles in $`\eta`$; the link to
GATE_6_CONTOUR's $`\Sigma`$, a contour at $`\varepsilon=0`$ reached with another regulator; and the comparison with the geometric cycle. So the timelike case is still not a chain-level identity.

*Checks* (criteria registered before each run).
- Separation at the kinks of $`U-D`$, and continuity across the three planes, at $`\varepsilon=0`$ and 0.01 and several $`T`$: pass. The registered control, the sign of $`\operatorname{Im}\alpha_i`$ reversed, does not
  fail at $`\varepsilon=0`$; it fails at $`\varepsilon=0.01`$ at a third of the points.
- *A test that can fail.* The integral of $`z^p`$ in $`D=4`$ over $`0<\beta<1`$ along the graph, over the rotated and over the real base, at $`\varepsilon=0.01`$, two squares and two weights, agrees to $`1.4\times10^{-5}`$ ($`2.3\times10^{-4}`$ on
  the coarser grid); the control is off by 5 to 32 per cent for the two power weights, and by 0.9 to 1.6 per cent for weight 1. By Cauchy's theorem this cannot see a discontinuity of $`h`$ in $`b`$, or the support of the homotopy.

Reviewed internally, with corrections: the first version claimed every $`p`$ and left the cut-off $`\chi`$ out.

*In the repository*, `timelike_base_field.displacement` and `tests/test_timelike_displacement.py`.

**Lemma MP (the region $`(-,+)`$ is the region $`(+,-)`$ relabelled).** Let $`\sigma`$ be the cyclic relabelling
$`i\mapsto i+1`$ of the cusps and edges (indices mod 4), and let $`q=p_4^{(+-)}`$. CUSP_LOCAL_MODEL section 14 ("The
other timelike region") uses the same $`\sigma`$ for the integrals, $`I_\varepsilon[z^p;s,t]=I_\varepsilon[z^{-p};t,s]`$;
GATE_6_PHASE uses it for the phase bound. This lemma carries it to the contour and to the timelike chains.

1. *The squares.* In `lorentzian_edges.light_like_square` the edges of $`(-,+)`$ at angle $`a`$ are those of
   $`(+,-)`$ at the same angle, shifted by one: $`p^{(-+)}_i=p^{(+-)}_{i-1}`$. With $`x_1=0`$ and
   $`x_{i+1}=x_i+p_i`$, this gives $`x^{(-+)}_i=x^{(+-)}_{i-1}+q`$, $`s^{(-+)}=t^{(+-)}`$ and $`t^{(-+)}=s^{(+-)}`$.
2. *Every square of either region.*
   - For real null $`p_i`$ with $`\sum p_i=0`$, $`p_1\cdot p_3=u/2`$ with $`u=-s-t`$. The Gram matrix of
     $`(p_1,p_2,p_3)`$ has determinant $`stu/4`$.
   - Where $`stu\ne0`$, Witt's theorem gives: the triple is determined up to $`O(1,3)`$ by $`(s,t)`$.
   - Exactly one of $`s,t,u`$ is positive, because the energies split two and two and
     $`\operatorname{sign}(p\cdot q)=\operatorname{sign}(p^0q^0)`$ for null $`p,q`$ (CUSP_LOCAL_MODEL section 14).
     So in $`(+,-)`$, $`u<0`$ and $`T=|t|/s<1`$. $`T=1`$ is $`u=0`$, the degenerate case $`p_1\parallel p_3`$,
     which $`stu\ne0`$ excludes.
   - The family $`a\in(0,\pi)`$ has $`s=4`$ and $`t=-2(1+\cos a)`$, so $`T=(1+\cos a)/2`$ takes every value in
     $`(0,1)`$ exactly once.
   - Hence every square of $`(+,-)`$ is one of the family up to $`O(1,3)`$, a translation and a positive scale. Every
     square of $`(-,+)`$ is one of the shifted family; there put $`T=-s/t`$.

   The full $`O(1,3)`$ is needed. For a square whose $`p_1`$ and $`p_2`$ are past-directed, the map is
   non-orthochronous. This is harmless:
   - every invariant $`x_{0i}^2`$, and its $`-i0`$, is a scalar under $`O(1,3)`$;
   - admissibility of a field is invariant;
   - $`\det\Lambda`$ can be made $`+1`$ by composing with the reflection in the spacelike normal of
     $`\operatorname{span}(p_1,p_2,p_3)`$, so the chain keeps its orientation.

   `Contour` itself is not Lorentz-covariant: it uses $`e_t`$, and Euclidean norms in the blend, the shrink and the
   cusp cutoff. So for a general square the chain is the push-forward $`\Lambda_*\Sigma`$ of the family's contour.
   The restriction $`0<T<1`$ of section 7 is no restriction within $`(+,-)`$.
3. *The contour.* For $`\Sigma`$ of `feynman_contour.Contour`, $`V^{(-+)}(y+q)=V^{(+-)}(y)`$ for every real $`y`$,
   exactly by construction. The map $`\sigma`$ is a relabelling and a translation, with no Lorentz transformation,
   and every ingredient is a symmetric expression in the cusps or translation-covariant:
   - the frame field $`V_j`$ is built from $`p_{j-1}`$, $`p_j`$ and $`x_j`$ alone, with its
     $`(\beta,\alpha)`$ ordering and the sign of $`D`$;
   - its weight is built from the opposite invariant $`x_{0,j+2}^2`$;
   - the centre, the far-field centres $`c_\mp=\text{centre}\mp\tau_0e_t`$ and the blend are built from the mean of
     the $`x_i`$;
   - the inner field is the sum over $`j`$, and `distance_to_edges` is symmetric.

   Hence $`x_{0,i+1}^2`$ on $`\Sigma^{(-+)}`$ at $`y+q`$ equals $`x_{0i}^2`$ on $`\Sigma^{(+-)}`$ at $`y`$. The frame of
   $`x_3`$ in $`(-,+)`$ is the frame of $`x_2`$ in $`(+,-)`$, with the same $`(\alpha,\beta,y_\perp,\rho)`$ and the
   same $`D=2p_{j-1}\cdot p_j>0`$.

   The weight's variable, $`z=(x_{13}^2/x_{24}^2)\cdot x_{02}^2x_{04}^2/(x_{01}^2x_{03}^2)`$ (as in
   `feynman_contour.log_z_imaginary_part`), is inverted: both factors swap. On the chain the branch follows, $`\log z\mapsto-\log z`$ term by
   term, as for the twistors at the far end (`twisted_cycle.far_end_lifted_periods`). An internal review summed the
   imaginary parts under $`\sigma`$ to $`4\cdot10^{-10}`$.
4. *Transfer.* Every chain, homotopy, bound and survey written for a timelike diagonal in $`(+,-)`$ in section 7
   transfers to $`(-,+)`$ under $`\sigma`$ and the translation by $`q`$. The integrand $`\prod_i1/x_{0i}^2`$ and the
   measure are unchanged. A weight $`F(z)`$ in $`(-,+)`$ corresponds to $`F(1/z)`$ in $`(+,-)`$, with the branch
   $`\log z\mapsto-\log z`$; for $`z^p`$ that is $`z^{-p}`$. So a statement in $`(+,-)`$ for $`p`$ in a set $`P`$
   holds in $`(-,+)`$ for $`p\in-P`$.

   The dictionary, from $`(+,-)`$ to $`(-,+)`$:

   | in $`(+,-)`$ | in $`(-,+)`$ |
   | --- | --- |
   | the frame of $`x_2`$, lines along $`p_1`$ | the frame of $`x_3`$, lines along $`p_2`$ |
   | the pinch pair $`\{1,3\}`$ | $`\{2,4\}`$ |
   | the wrong-side invariant $`x_{04}^2`$ | $`x_{01}^2`$ |
   | the chords of $`(3,4)`$ and $`(4,1)`$ | those of $`(4,1)`$ and $`(1,2)`$ |
   | the null lines $`L_{12}`$, $`L_3`$, $`L_4`$ | $`x_2+\mathbb Rp_2`$, $`x_4+\mathbb Rp_2`$, $`x_1+\mathbb Rp_2`$ |
   | the hyperplane $`a_3=0`$ | $`a_4=0`$ |
   | the cusp-cutoff zeros near $`x_3`$, $`x_2`$ | near $`x_4`$, $`x_3`$ |
   | the $`s`$-channel cut | the $`t`$-channel cut |
   | the special base points, Lemma H6 and its hypotheses | the same, relabelled |

   The slice functions (`timelike_rotated_zeros`, `_required_slope`, `_chord_coincidences`, `_slice_envelope`,
   `_rotation`) take cusp-local coordinates and fix no labels. `timelike_cusp_scan`, `timelike_margin_survey`,
   `timelike_homotopy_survey` and `_HighPrecisionSquare.frame_at` and `h` hard-code them: `p[0]`, `p[1]`, `x[1]`,
   and `frame_at` assumes $`P_0=(1,0,0,1)`$. Covariance covers them
   only with the labels shifted. An internal review reran `timelike_margin_survey` and `timelike_homotopy_survey` on
   the relabelled $`(-,+)`$ contour, and they reproduce the $`(+,-)`$ output to roundoff. Replacing `"+-"` by
   `"-+"` inside them is wrong: it builds the frame of $`x_2`$, where $`D=s<0`$.

*Proof.* Item 1 is read off the rows. In item 2, $`(p_1+p_2+p_3)^2=p_4^2=0`$ gives $`p_1\cdot p_3=-(s+t)/2`$, and the
determinant is $`2\cdot\frac s2\cdot\frac t2\cdot\frac u2`$. Witt's theorem extends the isometry between the spans
to $`\mathbb R^{1,3}`$, and $`p_4=-(p_1+p_2+p_3)`$ follows. Item 3 is the list above, with $`x_j\mapsto x_{j+1}`$
under the shift: each term of the inner field at $`y+q`$ in $`(-,+)`$ is the term of index $`j-1`$ at $`y`$ in
$`(+,-)`$. For the cross-ratio, $`\sigma`$ sends $`\{1,3\}`$ to $`\{2,4\}`$. Item 4 follows from items 1 and 3.
$`\blacksquare`$

*Remark (the other cusp with $`D>0`$ in the same region).* In $`(+,-)`$ the cusps $`x_2`$ and $`x_4`$ both have
$`D>0`$. They are related not by $`\sigma^2`$, which is not a row shift of `light_like_square`, but by
$`g(x)=\Lambda(x-c)+c`$. Here $`c`$ is the centre, $`\Lambda=-R_\pi`$, and $`R_\pi`$ is the rotation by $`\pi`$ about
the bisector of the spatial parts of $`p_1`$ and $`-p_3`$. $`\Lambda`$ is Euclidean-orthogonal, $`g`$ fixes the centre, and
$`\Lambda`$ sends $`e_t`$ to $`-e_t`$, so it is non-orthochronous. The far-field centres then swap together with the up and down
cones of the outer field. An internal review found $`V(gy)=\Lambda V(y)`$ to $`2\cdot10^{-16}`$ on 18 000 points. This
is checked, not proved here, and Lemma MP does not use it.

*Numerically* (run 40; criteria fixed before the run, failures kept). The run used 30 000 points of `sample_points`
over three angles (1.1, 0.3, 2.8). They cover generic points, points next to one or two cones, and points next to
the null lines. The registered measure is $`|\Delta|/(1+|\text{value}|)`$. That is absolute wherever the value is
small: in the whole inner zone, where $`|V|\lesssim10^{-7}`$, and next to the cones.
- *The fields.* By that measure they agree to $`2\cdot10^{-16}`$. An internal review measured the true relative
  difference at up to $`5\cdot10^{-11}`$, at $`|V|\sim10^{-13}`$.
- *The displaced invariants.* They agree to $`2.7\cdot10^{-13}`$ by that measure, and to $`1.1\cdot10^{-8}`$ relative
  next to the cones.
- *The frames.* They agree to $`1.8\cdot10^{-15}`$.
- *The controls.* The opposite translation and no translation both fail at about 92 % of the points. The other 8 %
  are points where $`V\equiv0`$ (the far spacelike wedge), where the comparison tests nothing.
- *The cross-ratio.* The registered check, $`|zz'-1|\le10^{-10}`$ where every $`|x_{0i}^2|\ge10^{-8}`$, failed at 99
  points, the largest $`3.3\cdot10^{-9}`$. That threshold was inconsistent with the tolerance on the invariants: at
  $`|X|=10^{-8}`$ the tolerance allows a relative error of $`10^{-4}`$.
  - A diagnostic registered afterwards finds all 99 points next to a cone ($`\min|X|`$ from $`2\cdot10^{-8}`$ to
    $`3\cdot10^{-5}`$). At each, $`|zz'-1|`$ is explained to first order by the invariants' own differences.
  - A post-hoc check by the internal review, in 40-digit arithmetic with the exact translation, gives
    $`|zz'-1|\le2.2\cdot10^{-16}`$ at all 99 points. With the run's rounded $`y+q`$ and positions, the same
    arithmetic gives up to $`9\cdot10^{-10}`$, which locates the roundoff.

*What it does not settle.*
- Lemma MP reduces $`(-,+)`$ to $`(+,-)`$; it proves nothing new in $`(+,-)`$. Whatever is open for a timelike
  diagonal there stays open in both regions.
- The transferred passage in $`(-,+)`$ closes along $`p_2`$ ($`\beta`$ first, with the pieces $`(1,2)`$ and
  $`(3,4)`$). The repository's existing $`(-,+)`$ material is along $`p_1`$: the "piece that works" $`(2,3)`$ of
  CUSP_LOCAL_MODEL section 14, Theorem 14.T, and the timelike substitutions in Proposition A″. Relating the two is
  not done.
- $`\sigma`$ also carries the $`(+,-)`$ piece $`(4,1)`$, for which Proposition R is not redone, to the piece
  $`(1,2)`$ of $`(-,+)`$.
- Section 7's numerics are at $`T=0.727`$ for the four-dimensional surveys and at $`T=0.3,0.727,0.9`$ for the slices.
  $`(-,+)`$ inherits them only at those values of $`-s/t`$.
- General squares are covered only through $`\Lambda_*\Sigma`$.

*In the repository*, `tests/test_region_relabelling.py` repeats the comparisons of the field, the
invariants, the frames and the branch of $`\log z`$ at three angles, with both controls. Reviewed internally twice, with
corrections. The first draft claimed the same for the other cusp with $`D>0`$ through the shift by two,
which is not a row shift; that claim is now the Remark, checked and not proved.

*What is not done* for a timelike diagonal. The first two items concern the end field of Lemmas H6 and H6′. Lemma TR
gives another base rotation; what it leaves open is listed with it.

- the conditions of Lemma H6 with constants. These are $`b_i>0`$, (M$`_T`$), $`\tau_{\rm eff}>0`$ for
  $`i=4`$ near the cusps, and the separate bound at $`a_4=0`$, together with the far zone
  ($`|y|\gtrsim\sqrt{\delta_0}/\nu_0`$). With the continuous end field of Lemma H6′ they hold numerically,
  including next to the hyperplanes $`a_i=0`$. The surveys of `contour_homology` still use the present
  envelope;
- the Stokes step, the analogue of Lemma H3:
  - the strip of arguments, since $`\operatorname{Im}C_4>0`$ off the
    zeros;
  - tubes around $`L_{12}`$, $`L_3`$, $`L_4`$ and the chord planes;
  - the side at infinity, where $`W`$ grows;
  - the face $`m=\varepsilon'`$. In $`D=4+2\eta`$ the rotation must also
    act on the extra directions ($`m\to(1+i\nu)m`$), or the pinch at
    $`y_{4D}=0`$, $`m^2=\beta(1-\beta)`$ is not resolved; then $`W`$ has
    a component in $`m`$.
- integrability (expected as in Lemma H4, with the rotation adding a
  Feynman sign to three invariants), and $`\varepsilon\to0`$ along the
  homotopy;
- the closing in $`\alpha`$ over a complex base, and the relation of the
  resulting keyhole chain to the edge pieces and their poles;
- in the region $`(-,+)`$, everything not done in $`(+,-)`$: Lemma MP reduces it to $`(+,-)`$.
  Relating the transferred passage, along $`p_2`$, to the repository's earlier $`(-,+)`$ material, along
  $`p_1`$, is also not done;
- the massive route: chains at fixed $`M>0`$ with $`\nu=\kappa M`$, which
  avoid the special base points (above), and their limit as $`M\to0`$.

The candidate came from an exploratory run that stopped before it was
reviewed. The slice identities are checked in the tests, and the
construction was reviewed, with the corrections above.

**What it does not cover.**

- A complete comparison chain for the integral over $`\Sigma`$. With
  spacelike diagonals the passage from $`\Sigma`$ to the keyhole chain is
  a homology in the sense of Proposition H (at fixed $`\varepsilon`$,
  then $`\varepsilon\to0`$ on the integrals), relative to the edges and
  the three null lines. All its lemmas are proved and reviewed, and the
  step from $`\Sigma`$ to the end chain is written at $`\varepsilon=0`$
  directly (Lemma H5 reviewed internally twice, Lemma H5′ once;
  corrections applied; a further error found by review 57, repaired by Lemma H2″ and confirmed by review 58; the faces next to the cusps by Lemmas H5″ and H7,
  reviewed twice). With a
  timelike diagonal it is not available.
- On the whole real domain the passage to $`Q`$ is an identity of
  iterated integrals. It is a homology on slabs (Theorem A), in the
  model.
- A timelike diagonal, except the piece that works in the tubes.
- In the model the capped cycle is capped on $`\rho=0`$, which there
  differs from $`z=-1`$ by the frozen propagator. For the full integrand
  the two agree on the exceptional divisor (Proposition T‴).
- The uniqueness statement is for powers.
- A separate review checked Lemmas T1 and T2, Theorem T and their code.
  A second one checked Propositions T′, T″, T‴ and A′, Theorem A and
  this list. It confirmed the formulas, found the growth condition of
  Theorem A too weak and five other statements wrong, and its
  corrections are in the text. Neither checked the proofs of the cited
  theorems, the swept chains of Theorem A (2) beyond the estimates
  given, or integrability over all $`\beta`$ for unbounded weights.
  Proposition A″ was added after both and had a review of its own,
  which re-derived part 1 in 30-digit arithmetic and parts 2 and 3 with
  its own quadrature and a keyhole of two lips and a circle. It found
  the hypothesis on $`f`$ too weak, with a counterexample that is now a
  test, and a step missing in the proof of part 3; both are corrected.
  The extension of part 3 along the edge $`(3,4)`$ beyond its corner,
  the bound $`\delta'`$ and the local forms in the remaining charts were
  added after that review. Proposition R′ had a review of its own,
  whose corrections are in the text. Proposition R, the timelike piece that
  works, the corollary of CUSP_LOCAL_MODEL section 11.5 and Corollary M′
  of GATE_6_BOUNDS had a further review, which re-derived every formula
  (including the exact proof for the divisor over $`x_3`$ and the
  timelike corner coordinates) with its own code and found one false
  pointwise bound in a proof, one statement that did not carry over to
  the timelike piece, and several stale or over-stated sentences; the
  corrections are in the text. It did not check parts 2 and 3 of
  Proposition R beyond the chart formulas and the partition.

## 8. What is open

| Problem | Current status | Where |
| --- | --- | --- |
| Cusp-local regularised chain | Proved under the stated model hypotheses; reviewed | Lemmas T1, T2; Theorems T, A |
| Full-integrand chain comparison inside the edge tubes | Established for the reduced form with the transverse angle integrated, spacelike diagonals and the timelike piece that works; reviewed | Proposition A″ |
| Single pole of an edge piece | Proved: no single pole beyond that of the regulated circle functional, for $`z^p`$ at every square and either sign of $`\varrho`$, and for the weights of section 12 with spacelike diagonals; reviewed | CUSP_LOCAL_MODEL 11.5, corollary |
| First-order expansion of the full regulated integral | Proved in all three regions, where the certificate passes; reviewed | GATE_6_BOUNDS, Corollary M′ |
| Keyhole chain outside the tubes | Written out in full: part 1 next to the prolongation of $`(1,2)`$; part 2 in three charts next to $`x_3`$ and, near the direction of $`(3,4)`$, in the coordinates of Proposition T″, where the crossing of the tube boundary with the keyhole is a fixed corner; part 3 with a dominating function; Lemma M for moving boundaries. Reviewed with corrections, including the last two steps (the outer end of the $`(3,4)`$ region joined to the lips; the circle radius in part 3 capped). The faces reproduce the exact single pole | Propositions R, R′; Lemma M |
| Passage from the contour $`\Sigma`$ to the keyhole chain as a homology | Spacelike diagonals, $`0<\eta<\tfrac12`$: a homology in the sense of Proposition H (at fixed $`\varepsilon`$, then $`\varepsilon\to0`$ on the integrals), relative to the edges and $`L_{12}`$, $`L_3`$, $`L_4`$. Shrink, straight homotopy to a null field along $`p_1`$ whose amplitude vanishes at the cusps, closing in $`\alpha`$. Step 2 by Lemma H1 (on the wrong side $`\vert h\,a_i\vert\le(h_0/w)\vert x_{0i}^2\vert`$) and the margin of Lemma H2 (its cusp case uses $`\vert d_\perp\vert\le(3\Psi)^{2/3}`$ on $`L_{12}`$ beyond the cusps). Stokes at fixed $`\varepsilon`$ (Lemma H3), then $`\varepsilon\to0`$ on both ends (Theorem 13.3 and Lemma H4). Lemma H2 is proved with the constants of the certificate. At $`\varepsilon=0`$ directly, for the step from $`\Sigma`$ to $`\Sigma_1`$: Lemma H5 (along step 2, where $`b_i\ge0`$, each invariant is at least $`h_0/(2w)`$ times the smaller of its values on the shrunk contour and on $`\Sigma_1`$; numerically 1) and Lemma H5′ (along the shrink, at least a quarter of its value on the shrunk contour in the inner zone and beyond $`\varrho_1`$; numerically 1, also at 40 digits on the cancellation set) give one majorant, and the tube faces around the edges and the lines tend to zero along sequences of radii. Reviewed internally (H5 twice, H5′ once), corrections applied; an error on the right side beyond $`x_3`$ and $`x_4`$, found by review 57, is repaired by Lemma H2″ (confirmed by review 58). The faces next to the cusps: Lemma H5″ (along step 2, at least $`h_0/w`$ times $`\max(\vert x_{0i}^2\vert,2(1-t)b_i)`$) and Lemma H7 (rank-one split of the face, pairing of the derivatives of $`h`$ with the components of $`\sigma V`$, $`f_j(\delta)\le C(\delta\int_{F_\delta}G+\int_{T_\delta(L_j)\cap B_r}G+\delta^\eta L_\delta^2)`$); reviewed internally twice, with corrections; the side of the line tube next to the cusps is argued, and checked numerically only at $`x_2`$ on an exact local model (GATE_6_PROOF section 6, item 5). Lemma H4 is proved region by region, with explicit local bounds at the cusps (a loss on one cone, or at $`x_1`$, $`x_2`$ on one of two cones on disjoint shells, that costs a logarithm); reviewed, with ten corrections, which also proved the separation of the two groups of zeros. Without the cutoff at the cusps there is a genuine zero within $`10^{-11}`$ of $`x_3`$ (80 digits; confirmed independently at 150 digits, winding number 1). Reviewed, with corrections. Timelike: on $`\rho=\beta(1-\beta)`$, $`0<\beta<1`$, the zeros of $`x_{01}^2`$ and $`x_{03}^2`$ pinch, so there is no chain over the real transverse domain. A candidate over the base rotated by $`y\to(1+i\nu)y`$ separates the pinching zeros by $`\nu(2i-\nu)`$ and needs a null field only for $`x_{04}^2`$. A constant rotation fails near the chords of the closing edges (3,4) and (4,1), so the rotation is switched off there; the slope the null field needs is then bounded on all samples, and admissible end fields exist slice by slice. With the McShane envelope of the slice conditions as null field, the four-dimensional homotopy has no zero on the wrong side on 11 149 probes in four sampling families (float64; an internal review's independent search, 10 320 probes, found none either). Near the cusps the cusp cutoff is needed: without it there are microscopic zeros near $`x_3`$ and $`x_2`$; with it none on 4 341 points at 60 digits. The homotopy is reduced to three pointwise conditions (Lemma H6, proved), which hold on the sampled points (ratio at most $`4.3\times10^{-4}`$). The envelope as defined is not continuous in the base and is unbounded next to the null hyperplane through $`x_3`$, where (M$`_T`$) fails. Lemma H6′ gives a continuous end field, the clamp of 0 between two McShane envelopes with the slope and strictness taken from the opposite pairs and no cap. Its proof uses Lemma C′: opposite zeros are separated off the chords, proved from exact identities. Reviewed internally twice, with corrections. With it (M$`_T`$) holds next to the three hyperplanes on 11 896 points (largest ratio $`4.9\times10^{-10}`$), where the present envelope fails at 2 150. The region $`(-,+)`$ is the relabelled $`(+,-)`$ (Lemma MP, reviewed internally twice). The envelope's strictness includes half the rotation's margin: without it the end chain touches the divisor on a codimension-2 surface next to the pinch sphere. With a uniform mass $`M`$ and a constant rotation below $`\nu_*\propto M`$ the chord coincidences and the special base points disappear (slope at most 1, uniformly as $`M\to0`$ along $`\nu=\kappa M`$; predictions fixed beforehand); the limit $`M\to0`$ as chains is not done. Reviewed internally, with corrections. Not proved: those conditions with constants, the Stokes step (with the rotation acting on the extra dimensions), integrability, the closing over the complex base | Proposition H |
| Full timelike chain comparison | Not proved. The obstruction is explicit: in the other piece the zeros of $`x_{01}^2`$ and $`x_{03}^2`$ pinch the real $`\alpha`$ line from opposite sides on $`\rho=\beta(1-\beta)`$, so no chain over the real transverse domain exists and the question becomes part of the passage from $`\Sigma`$. A rotation of the slice base separates that pinch without being switched off at the edges, with a bounded slope for the displacement that $`\alpha`$ still needs, and leaves the weight-1 integral at $`\varepsilon>0`$ unchanged (Lemma TR). A displacement in $`\alpha`$ that is continuous in the base then gives a chain at $`\varepsilon>0`$, homotopic to the real domain, for $`z^p`$ with $`\vert\operatorname{Re}p\vert<1-2\eta`$ (part 5, Proposition TR; reviewed internally, with corrections). $`\varepsilon\to0`$ and the comparison with the geometric cycle are not done | "Where the attachment stops"; Lemma TR, Proposition TR |
| Weights for which the keyhole circle cannot be shrunk | Partly done, with the circle kept: for $`z^p`$, $`-1<\operatorname{Re}p<1-\eta`$, $`p\ne0`$, by continuation in $`p`$, and for $`f`$ holomorphic with polynomial growth on $`\vert\operatorname{Im}L\vert<\pi+\delta_1`$; the circle $`\vert u_3\vert=r_0(b^2+\rho/\beta)`$ is fixed in the fibre of the $`b`$- and $`\lambda`$-charts next to $`x_3`$ (the $`\alpha`$-chart has lips only), which removes the step left open there; near $`(3,4)`$ the keyhole is replaced by the loop $`H`$ of Proposition A″, cut at $`\vert Y_2\vert=Y_{\max}`$ and joined to the lips, so no circle is needed there; reviewed | Proposition R′ |
| The keyhole chain as a chain | Absolutely integrable, slice by slice dominated by the end chain's majorant, for keyholes comparable to the distance to the nearest zero (largest ratio 0.27 on 620 lines against the pre-set bound 10); the passage to the later keyholes is still a family of slice homologies; reviewed internally, with corrections | Lemma S′ |
| One class in twisted homology | The contour, the shrunk contour, the end chain and the keyhole chain plus the vertical face $`F_0`$ are one class in locally finite twisted homology of the complement $`X\subset\mathbb C^5`$; reviewed internally twice. A fuller assembly failed internal review and is recorded | Theorem L |
| Compactification and non-resonance | On the quadric compactifying the $`D`$-dimensional space the boundary has normal crossings except on the four edges and one point at infinity; blowing up the cusps and that point, then the edges with weights $`(1,1,1,2)`$, gives orbifold normal crossings (Singular, 31 charts, three controls that fail). For $`p\notin\mathbb Z`$, $`2\eta\notin\mathbb Z`$ ordinary and locally finite homology agree; reviewed internally, with corrections | Lemma C |
| Lifting the reduced chains | The transverse fibre over the frame-free reduced space is a segment with weight $`c_\eta\sigma^{\eta-1/2}`$; the reduced forms are its push-forwards in every frame; chains lift to locally finite chains in $`X'`$. The decomposition into corner chains follows under two hypotheses (the keyhole passage; chain versions of the integral-only steps), which Proposition P′, Lemma A‴ and Lemma O give for both edge pieces, with the quarter claim of part 2 of R proved at real base points and, under three added conditions, at complex ones (Lemma Q); it needs $`R_y\ge R_xR_Y`$, and at complex points $`R_x\le0.1`$, $`R_x^2A_1\le R_Y`$, $`c_1\ge2.4R_Y`$. Lemma O's carry-over is inherited from the first piece at $`T'=1/T`$, checked slice by slice and for the joins around $`(4,1)`$. Tameness is reduced to that of the remainder, which Lemma W and Proposition W give for its solid chains for $`-1<p<0`$, continued in $`p`$ as $`\langle\operatorname{reg}K,\Omega\rangle=\int_{K'}\Omega`$; Proposition W′ gives the faces of the remainder, $`C_{\rm tube}`$ and $`F_0`$ (Lemma V; six rows argued rather than checked, the J2 faces among them; $`F_0`$'s terms at $`I`$ counted, one of them after the count registered for it failed), after correcting Proposition W's action at $`Y`$. Each of these was reviewed internally, with corrections. Corollary D gives the tameness of $`K`$ directly on Lemma S′'s range, without W′'s six argued rows: Proposition D deforms the exponents by $`X_1^{s_1}\cdots X_4^{s_4}m^{s_m}`$ on the compactification with $`C_\infty`$ blown up, and Lemma B lists the divisors that $`K`$'s closure meets (Singular for the normal crossings, for every $`T>0`$; an exact linear programme for the deformation). The regularising cycle is constructed in that relative form through the real oriented blow-up (Proposition RB; reviewed internally twice). Reviewed internally, with corrections; one registered test of the review failed its ratio rule. Proposition F carries the decomposition to the weights of GATE_6_BOUNDS Lemma 3 with a strip wider than $`2\pi+4e`$ plus Proposition H's margin (the benchmark weights and the three-loop weight), as an identity of periods over the same chains superposed from powers on two lines; not as a class identity for those weights (reviewed internally, with corrections) | Lemma P, Proposition P′, Lemma Q, Lemma A‴, Lemma O, Lemma W, Proposition W, Lemma V, Proposition W′, Proposition F, Lemma B, Proposition D, Corollary D. The review of the assembled argument (run 41): the decomposition must use tube-local corner chains at the near ends; complex base points in Lemma M's chart next to $`(3,4)`$ are settled by Lemma Q′ (run 43; reviewed internally). Review 44 of a restatement of the other two pieces found the proof not yet valid, and found the $`\alpha`$-chart and part 1 of R and R′ without explicit bounds; those are now Lemma Q″ (run 45; reviewed internally) |
| The capped lift of GATE_6_PROOF | Not touched; the position-space route does not use it | GATE_6_PROOF section 6 |

- **The comparison chain for $`\Sigma`$.** Section 7 gives it in the
  cusp-local model, attaches the Lorentzian chain to it on a slab
  through the cusp (Theorem A), and shows that for the full integral the
  three corners of an edge piece carry its whole double pole, with the
  compact chain at the near end a tube over the geometric cycle
  (Propositions T′, T″, T‴, A′). For the integral over $`\Sigma`$ itself,
  with spacelike diagonals, a comparison chain is assembled from section 7:
  - Proposition H at $`\varepsilon=0`$;
  - Lemmas S and S′, and Theorem L;
  - Proposition P′ with Lemmas A‴, O and Q;
  - Proposition A″ and Lemma T3;
  - the periods by Corollary D and Proposition F.

  Its internal review (run 41) left three pieces missing. They are now supplied, the third by Lemma Q′ and the first two by Proposition CH
  ([GATE_6_CHAIN](GATE_6_CHAIN.md)), for every square with $`\tfrac14\le T\le4`$. With a timelike diagonal a chain is available at positive displacement only (Proposition TR). Nothing is done in the capped lift of GATE_6_PROOF sections 2
  to 5 with its rim collisions and grouped meridians; in position space
  the collisions are the pinches at the collinear lines, and they are
  resolved by the blow-up, not by grouping contours. GATE_6_PROOF
  section 6: condition 1 (the capped lift) is untouched, and condition 2 is not closed.
- **The passage from $`\Sigma`$ to the keyhole chain as a homology.**
  With spacelike diagonals it is a homology in the sense of Proposition
  H (at fixed $`\varepsilon`$, then $`\varepsilon\to0`$ on the
  integrals), relative to the edges and the three null lines. All its
  lemmas are proved and reviewed. With a timelike diagonal it is not
  available. The attachment
  in the tubes around the edges is Proposition A″, and Propositions R
  and R′ treat the rest one divisor at a time, written out in full.
- **Weights singular inside the strip**, and **subleading poles**.

Whether the first item can be closed is not known. Section 7 shows that
the mechanism works where the integrand is a power of the two divisor
coordinates times a function holomorphic in them, and Proposition T′
that the full integrand has that form next to each cusp after the
transverse integral, and Proposition T″ the same at the far end. What
is missing is listed in section 7 under "Where the attachment stops".

The collisions of GATE_6_PROOF occur in its lift over the
Feynman-parameter simplex. In position space the zeros that can pinch
the path meet from opposite sides only on the edges, with spacelike
diagonals, and the certificate states that $`\Sigma`$ passes all of them
at every square. That removes the collisions from the proof of
Theorem G. It does not resolve them in the lift.

## 9. What is not claimed

- No comparison chain for the integral over $`\Sigma`$; the one of
  section 7 is in the cusp-local model.
- $`F`$ is an input. The geometry gives the cycle, not the weight.
- The class of weights is that of Lemma 3: holomorphic in $`\log z`$ on a
  strip wider than $`\Phi`$, with polynomial growth.
- In all three regions the Lorentzian side depends on the certificate,
  which is verified by computer in interval arithmetic with one library
  (mpmath) and has been re-implemented by automated reviews.
- The selection of the cycle by the real Lorentzian structure and the
  prescription $`-i0`$ is physical input. It is not derived from
  positivity.
- The numerical integral over $`\Sigma`$ exists for spacelike diagonals
  only. Its five runs test that $`\Sigma`$ passes the zeros on the
  Feynman side and the value; a paired comparison tests the displacement
  and its Jacobian (GATE_6_CONTOUR section 12 D).

## 10. Gluon amplitudes, polygons and spin chains

These came up as possible extensions. The statements about the
literature below are from general knowledge and were not checked against
the papers.

- **Gluon scattering.** In planar $`\mathcal N=4`$ super Yang–Mills the
  four-cusp light-like Wilson loop is dual to the four-gluon amplitude,
  with $`x_i-x_{i+1}=p_i`$, $`s=x_{13}^2`$, $`t=x_{24}^2`$. This duality is
  an input from the literature, not something derived here. Granting it,
  the double pole of these documents is the leading infrared divergence
  of the logarithm of that amplitude, with coefficient the cusp anomalous
  dimension; $`s,t<0`$ is the region with no cut in $`s`$ or $`t`$ and
  the other two are the $`s`$- and $`t`$-channels. No derivation is needed
  to use the results in that language. Two cautions: the form of the
  single pole (Theorem U) reflects the structure of the box and depends
  on conventions, and the phases here, $`(-t+i0)^\eta`$ for $`t>0`$ and
  likewise in $`s`$, are the complex conjugates of the usual amplitude
  convention (GATE_6_BOUNDS section 5).
- **Polygons with more than four cusps.** This would need a derivation.
  The cusp-local model uses only two adjacent light-like edges, so it
  applies at each cusp of any light-like polygon, and the expected
  statement is that the double pole is a sum over the cusps. But for
  more than four cusps the insertion function depends on several
  cross-ratios, not on $`z`$ alone, and the reduction of the full
  integrand to its cusp-local pieces uses the four-point structure. It
  is a natural next problem and is not attempted.
- **Closed spin chains.** The dimension of twist-two operators at large
  spin grows like $`\log S`$ with a coefficient proportional to the cusp
  anomalous dimension (twice it, in a common normalisation), and in the
  planar theory the Bethe ansatz for the closed chain, assuming
  integrability, gives it at every coupling. Nothing in the proof needs
  it. It could serve as an independent source for the coefficients the
  contour rule is checked against, which are at present quoted from the
  literature. That would be a benchmark, not a derivation of the cycle.
- **The cusp at a finite angle.** The angle-dependent cusp dimension is a
  different function; at large boost it grows linearly with the
  light-like one as slope. Not needed here.
- **MHV diagrams, BCFW recursion, generalised unitarity.** These build
  the loop integrand, from which the weight $`F`$ is obtained by
  integrating all loops but one. They bear on the statement "$`F`$ is an
  input", not on the cycle or the double pole. Re-deriving the two- or
  three-loop weight with them is a separate and large computation and is
  not attempted.

## 11. The narrower questions

| Question | Status |
| --- | --- |
| Independent verification of the interval certificates | Partly. Several automated reviews re-derived the conditions and re-implemented the contour in high precision, and one found a missing factor, since corrected. The interval arithmetic itself is one library (mpmath). A second run with Arb would remove the dependence on a single library and has not been done |
| Global control of the grouped meridian construction | Not done (section 7) |
| Interchange of the Mellin transform with the integral, for the class of weights | Proved, given the certificate: GATE_6_BOUNDS section 5 step A with Lemma 3, including the necessity of $`\sigma<\eta`$ |
| Independent reproduction of the three-loop weight and its behaviour at $`z=-1`$ | The behaviour at $`z=-1`$ is exact, from the published files, by a method that does not use their numerics (THREE_LOOP_WEIGHT). The weight itself is not re-derived |
| Reproducibility of the test suite | Run repeatedly on one machine with the result stated in BENCHMARK_VALIDATION. Not yet run by anyone else or on another system |

## 12. Reproduce

```bash
PYTHONPATH=src python -m geocusp.solver equivalence                       # log^2 z + pi^2 at s = t
PYTHONPATH=src python -m geocusp.solver equivalence --ratio 0.376 --etas 0.1 0.01 0.001
PYTHONPATH=src python -m geocusp.solver equivalence --logs 0 --amplitude 1 --exponent 0.3
PYTHONPATH=src pytest -q tests/test_solver.py -k equivalence
PYTHONPATH=src python -m geocusp.solver twisted --etas 0.3 0.1 0.01   # section 7: the four terms and the limit
PYTHONPATH=src python -m geocusp.solver attachment                    # the three corners, the chart, the constraints
PYTHONPATH=src python -m geocusp.solver attachment --eta 0.05 --edge-piece   # and the whole edge piece (a minute)
PYTHONPATH=src python -m geocusp.solver singlepole --exponent -0.3         # the single pole: closed form, the box, the faces
PYTHONPATH=src pytest -q tests/test_single_pole.py                           # about three minutes
PYTHONPATH=src pytest -q tests/test_contour_homology.py                      # Proposition H, a few seconds
PYTHONPATH=src python scripts/make_gate6_figures.py single_pole               # the figure of section 7
PYTHONPATH=src pytest -q tests/test_twisted_cycle.py
PYTHONPATH=src python -m geocusp.solver branches --end far --corner 1  # weights with branches at the far end
PYTHONPATH=src python -m geocusp.solver margins                        # Lemmas H5'' and S'
PYTHONPATH=src python -m geocusp.solver lift                           # Lemma P
PYTHONPATH=src python -m geocusp.solver boundary                       # Lemma C (needs Singular)
PYTHONPATH=src python -m geocusp.chain_tameness all                    # Lemma B, Proposition D, Corollary D (Singular for D10, D13)
PYTHONPATH=src pytest -q tests/test_chain_tameness.py                  # about half a minute
PYTHONPATH=src python -m geocusp.blowup_regularisation all             # Proposition RB, run 38 (rb2b about 40 minutes)
PYTHONPATH=src pytest -q tests/test_blowup_regularisation.py           # under half a minute
PYTHONPATH=src python -m geocusp.timelike_end_field                    # Lemmas H6' and C', run 39 (seconds)
PYTHONPATH=src pytest -q tests/test_timelike_end_field.py tests/test_region_relabelling.py   # Lemmas H6', C', MP
PYTHONPATH=src python -m geocusp.solver basis                          # the twisted cohomology in Baikov variables
PYTHONPATH=src python -m geocusp.solver basis --fast --frame          # the Baikov frame (GATE_6_PROOF)
PYTHONPATH=src python scripts/make_gate6_figures.py --html             # the figures, with interactive versions
```

The first commands give the geometric period on the capped cycle, the same
period along three paths between the lips, and the regulated Lorentzian
functional at several $`\eta`$ with its distance from the period divided
by $`\eta(1+|\log(s/t)|)`$. The Lorentzian numbers are the Mellin–Barnes
function for spacelike diagonals in units $`|t|=1`$, not an integral
over $`\Sigma`$; for $`z^p`$ with $`|p|\ge\eta`$ they are its continuation
in $`p`$. No timelike case is exercised by the command.
