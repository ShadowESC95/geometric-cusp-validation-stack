# Gate 6: the Lorentzian chain on the weighted divisor

**Status.** This document compares the Lorentzian Feynman contour with the
capped weighted-divisor cycle locally, at a light-like edge, by a route that
does not use the regulated cap of [GATE_6_PROOF.md](GATE_6_PROOF.md). It
contains:

- **the edge statement** (sections 2 to 6): the real integration region,
  with the $`-i0`$, maps to a path between the two lips of $`z=-1`$; exact
  algebraic identities, confirmed numerically to $`10^{-7}`$ or better;
- **the weights and the resolutions** (section 3): where the weights
  $`(1,1,2)`$ come from, the fans at an edge and at a cusp, and one global
  resolved space, the octahedral blow-up of $`G(2,4)`$;
- **the passage to the double pole** (section 7), treated in full in
  [GATE_6_BOUNDS.md](GATE_6_BOUNDS.md), which also corrects one statement of
  section 7: the double pole must be taken with an analytic regulator, not a
  hard cutoff.

The comparison of the two cycles as global chains is in
[GATE_6_GLOBAL.md](GATE_6_GLOBAL.md) section 7 and is still open. The
reviews are internal; nothing here has been read by a specialist. Section 8
lists exactly what is and is not established.

Code: `src/geocusp/lorentzian_cusp.py`. Tests: `tests/test_gate6_closure.py`.
Example 61: `examples/lorentzian_cusp_contour.py`.

## 1. Result

Take the frozen-loop integral

```math
x_{13}^2x_{24}^2\int d^4x_0\,
\frac{F(z)}{x_{01}^2x_{02}^2x_{03}^2x_{04}^2},
\qquad
z=\frac{x_{02}^2x_{04}^2x_{13}^2}{x_{01}^2x_{03}^2x_{24}^2},
```

with every $`x_{0i}^2`$ carrying $`-i0`$, on a light-like square with
spacelike diagonals $`s=x_{13}^2<0`$, $`t=x_{24}^2<0`$ (metric $`+,-,-,-`$).
Write $`F(z)=f(\log z)`$.

**Edge statement.** Let $`x_0`$ approach the point $`x_2+\beta p_2`$ of the
null line through $`x_2`$ and $`x_3`$ ($`p_2=x_3-x_2`$). The integral over the
directions transverse to the line produces a collinear logarithm whose density
in $`\beta`$ is

```math
\frac{d\beta}{\beta(1-\beta)}\times
\begin{cases}
-2\pi i\,M[F], & 0<\beta<1,\\[2pt]
0, & \beta<0\ \text{or}\ \beta>1,
\end{cases}
\qquad
M[F]=\frac{1}{2\pi}\int_{-\pi}^{\pi}F(e^{i\phi})\,d\phi ,
```

up to a constant independent of $`F`$. The factor $`M[F]`$ arises as the
integral of $`f(L)\,dL`$ along the image of the real Lorentzian contour in
the $`L=\log z`$ plane. That image is an explicit path from $`L=i\pi`$ to
$`L=-i\pi`$; it is homotopic, with endpoints fixed, to the segment
$`L=i\phi`$, which is the unit circle.

**Consequences.**

1. The remaining $`\beta`$ integral diverges logarithmically at both ends of
   the segment, the two cusps. This is the origin of the double pole, whose
   coefficient is proportional to $`M[F]`$. That last statement is not
   proved from the edge statement: the edge density is not uniform as
   $`\beta\to0`$, and the proof of the double pole
   ([GATE_6_BOUNDS.md](GATE_6_BOUNDS.md) section 5) goes through the
   Mellin–Barnes form instead.
2. In the coordinates of the weighted blow-up (section 3) the Lorentzian
   chain and the capped cycle of
   [example 36](../examples/weighted_boundary_cycle.py) have the same class
   in the $`z`$ fibre, relative to the cap $`z=-1`$. The comparison chain is
   the region of the $`L`$ plane between the two paths (section 6).

## 2. Kinematics at the edge (exact)

Let $`p_1=x_2-x_1`$ and $`p_2=x_3-x_2`$ be the null edges at the cusp
$`x_2`$, with $`2p_1\!\cdot p_2=s`$. Decompose

```math
x_0=x_2+\alpha p_1+\beta p_2+y_\perp,\qquad \rho=|y_\perp|^2 .
```

Then, exactly,

```math
x_{02}^2=w,\qquad x_{01}^2=w+q_1,\qquad x_{03}^2=w+q_3,
\qquad
w=\frac{q_1q_3}{|s|}-\rho,\quad q_1=\beta s,\quad q_3=-\alpha s ,
```

and on the plane $`y_\perp=0`$, exactly,
$`x_{04}^2=t(1+\alpha-\beta)+\alpha\beta s`$. On the edge itself ($`\alpha\to0`$) the
fourth propagator is $`t(1-\beta)`$: spacelike inside the segment and
timelike beyond the far cusp.

The transverse integral at fixed $`(q_1,q_3)`$ is, up to the constant
$`1/x_{04}^2`$,

```math
K_f(q_1,q_3)=\int_0^\infty d\rho\,
\frac{f(L(w))}{w\,(w+q_1)\,(w+q_3)},\qquad w\to w-i0 .
```

The same $`-i0`$ enters all three factors and $`L`$, because all three
depend on $`y^2`$ alone. The integrand is therefore the boundary value of one
function holomorphic in the lower half $`w`$ plane.

## 3. Dictionary with the weighted divisor

In the chart $`A=e_1+ae_3+be_4`$, $`B=e_2+ce_3+de_4`$ of
`strict_cusp_weighted_blowup`,

```math
\langle AB12\rangle=ad-bc,\quad
\langle AB23\rangle=d,\quad
\langle AB14\rangle=-a,\quad
\langle AB34\rangle=1,\qquad
1+z=\frac{bc}{ad}.
```

| Weighted chart | Position space | Weight |
| --- | --- | --- |
| $`a`$ | $`x_{01}^2\propto\beta`$, position along the edge | 0 |
| $`d`$ | $`x_{03}^2\propto\alpha`$ | 2 |
| $`bc`$ | $`\rho=\vert y_\perp\vert ^2`$ | 1 + 1 |
| $`ad-bc`$ | $`x_{02}^2=w`$ | 2 |
| phase of $`b`$ | angle $`\theta`$ of $`y_\perp`$ | 0 |
| $`1+z=bc/(ad)`$ | $`1+z=\rho\vert s\vert /(q_1q_3)`$ at the cusp | 0 |

The strict cusp line $`b=c=d=0`$ is the null line through $`x_2`$ and
$`x_3`$; $`a=0`$ is the cusp $`x_2`$. The weights $`(1,1,2)`$ of the blow-up
are the collinear scaling $`y_\perp\sim\lambda`$, $`\alpha\sim\lambda^2`$.
The exceptional divisor $`E`$ has coordinates $`(a,z,\theta)`$, and the
radial variable $`\lambda`$ carries the collinear logarithm. The tests check
the bracket identities, the equality of the twistor and position-space cross
ratios, and that the strict line is the edge.

On $`E`$ the cap $`bc=0`$ is exactly $`z=-1`$.

**What is exact here and what is not.** The bracket identities, the
relation $`1+z=bc/(ad)`$ and the equality of the twistor and position-space
cross-ratios are exact. The rows of the table are statements at leading
order in the collinear scaling, up to factors that depend on $`a`$ and on
the frame: for instance $`x_{03}^2=q_3(1+q_1/|s|)-\rho`$, and the last row
holds in the further limit $`q_1\to0`$. On the divisor at fixed $`a`$ the
exact statement is $`1+z=\rho|s|/(q_1x_{03}^2)`$. What is established about
the weights $`(1,1,2)`$ is that they match the scaling orders
$`y_\perp\sim\lambda`$, $`\alpha\sim\lambda^2`$.

*Where the weights come from* (exact; `pinch_regions`, `tests/test_pinch_regions.py`).

**The pinch.**
- The polar divisor $`\{a\,d\,(ad-bc)=0\}`$ fails to have normal crossings
  exactly on the two null lines through the cusp: $`b=c=d=0`$ (the edge
  $`(2,3)`$) and $`a=b=c=0`$ (the edge $`(1,2)`$).
- These are the collinear permanent pinches, and they meet at the soft one.
  The pair $`a=0`$, $`d=0`$ always crosses normally.
- Near a generic point of the edge ($`a`$ a unit), the components $`d=0`$
  and $`d=bc/a`$ are tangent along the line.

**The weights.** Take a toric blow-up with weights $`w=(w_b,w_c,w_d)`$.
Along its exceptional divisor the form has a pole of order
$`1-\max(0,\,w_b+w_c-w_d)`$, and $`1+z=bc/(ad)`$ has weight
$`w_b+w_c-w_d`$. So:

- The pole is a log pole on the closed half-space $`w_d\ge w_b+w_c`$.
- There is no pole where $`w_d<w_b+w_c`$. There $`z\equiv-1`$ on the
  divisor. The ordinary blow-up $`(1,1,1)`$ is of this kind, which is the
  zero radial residue noted above.
- $`z`$ is a non-constant coordinate on the divisor exactly on the *tie
  plane* $`w_d=w_b+w_c`$, where $`d^2`$ and $`bcd`$ balance. This is the
  Newton-polytope condition of the method of regions.
- Off the tie plane, inside the half-space, $`z\equiv\infty`$ on the
  divisor. For example $`(1,0,2)`$ gives a log pole but no function of
  $`z`$.

So the propagator asymptotics, with the requirement that the residue be a
function of $`z`$, single out the tie plane. They do not single out
$`(1,1,2)`$ within it: $`(1,0,1)`$ and $`(0,1,1)`$ also give log poles with
$`z`$ a coordinate. What singles it out
is the real structure. On the real slice $`|c|\propto|b|`$ (the reality
conditions below), and the involution exchanging $`b`$ and $`c`$ fixes, among
the primitive tie rays, only $`(1,1,2)`$. It swaps $`(1,0,1)`$ and
$`(0,1,1)`$. So $`(1,1,2)`$ is the divisor that the Lorentzian real cycle
reaches.

**Smoothness.**
- The $`(1,1,2)`$ blow-up alone gives normal crossings in all three charts,
  with a $`\mathbb Z/2`$ orbifold point: the cone
  $`\{e_b,e_c,(1,1,2)\}`$ has index 2.
- A smooth fan symmetric under $`b\leftrightarrow c`$ also needs the rays
  $`(1,0,1)`$ and $`(0,1,1)`$, which carry log poles and are swapped by the
  real structure, and $`(1,1,1)`$, which carries no pole.
- In all seven of its charts the divisor has normal crossings. The
  strict transforms of $`b=0`$ and $`c=0`$ are not counted: they are $`z=-1`$,
  where neither the form nor $`z^p`$ is singular.

These four statements were set before the computation was run. (An
earlier version of this paragraph said that the log poles lie exactly on
the tie plane. The fan checked has no off-tie ray in the half-space other
than $`e_d`$, so the check did not see the difference.) The first
run had two errors in the test itself: a degenerate cone in the fan, and the
strict transforms of $`b=0`$, $`c=0`$ counted as divisors. Once those were
fixed, all four hold.

**The corner at the cusp** (`cusp_fan_report`). In the four variables
$`(a,b,c,d)`$ the form has a pole of order
$`1-\max(0,\,w_b+w_c-w_a-w_d)`$, and $`z`$ is a coordinate on the divisor
exactly on the tie hyperplane $`w_a+w_d=w_b+w_c`$. The intersection of that
hyperplane with the orthant is a cone over a square, whose centre is the
soft ray $`(1,1,1,1)`$.

The expectations were set before the run: a smooth fan from the soft ray,
the four tie rays of the square and the rays of the two edges' fans. With
the rays fixed by $`b\leftrightarrow c`$ inserted first, the fan has
these properties:

- It has 20 cones on 13 rays and is smooth.
- It is symmetric under the real structure $`b\leftrightarrow c`$.
- Every cone lies on one side of the tie hyperplane.
- Every cone lies on one side of the tie hyperplane, so in every chart the
  strict transform of $`ad-bc`$ is a unit, or a unit times
  $`(1-\text{monomial})`$. It is then smooth and transverse to every
  coordinate stratum, so the divisor has normal crossings. (An earlier
  version gave as the reason that one monomial is a single variable or a
  constant. That inference is invalid: $`u_i-u_j`$ does not cross
  $`u_i=0`$ and $`u_j=0`$ normally. The conclusion held for this fan only
  because it respects the tie hyperplane. An internal review found the
  gap, and the check in `cusp_fan_report` now requires a constant term.)
- The form has a log pole exactly on the rays of the half-space
  $`w_a+w_d\ge w_b+w_c`$.
- $`z`$ is a coordinate on seven divisors: the soft ray $`(1,1,1,1)`$, the
  four tie rays, and the two edge rays $`(0,1,1,2)`$ (the edge $`(2,3)`$) and
  $`(2,1,1,0)`$ (the edge $`(1,2)`$).
- The other two new rays, $`(0,1,1,1)`$ and $`(1,1,1,0)`$, carry no pole.

The order set before the run inserted the mirror pairs first. It gives the
same rays and the same properties except symmetry: subdivisions at $`v`$
and at its mirror do not commute while they share a cone. Inserting the
fixed ray $`v+\bar v`$ first separates them.

What this does not cover: the faces of GATE_6_GLOBAL Proposition H on the
null lines $`L_{12}`$, $`L_3`$, $`L_4`$, which are not on edges. This fan
also depends on the chart: at $`x_3`$ the two charts give fans that differ
by a flop. The next paragraph replaces it by one global space.

**One global resolved space** (`pinch_regions.octahedral_resolution`).
Work on $`G(2,4)`$, the lines $`AB`$ in twistor space: complexified,
conformally compactified position space. The torus $`T`$ of twistor
rescalings acts on it.

- *The configuration.*
  - *Fixed points.* $`T`$ has six fixed points, the lines $`(ij)`$: the
    four cusps and two points $`q_{13}=(13)`$, $`q_{24}=(24)`$. These two
    are null-separated from all four cusps; the real structure exchanges
    them, so neither is real.
  - *Invariant lines.* There are twelve: the pencils of lines through
    $`Z_i`$ in a plane $`Z_iZ_jZ_k`$. Four are the edges of the square, and
    eight join a cusp to $`q_{13}`$ or $`q_{24}`$.
  - *Invariant surfaces.* There are eleven: the eight $`\alpha`$/$`\beta`$
    planes, and three quadrics $`Q(ij|kl)\cong\mathbb P^1\times\mathbb P^1`$,
    the lines meeting two opposite fixed lines.
  - Points, lines and planes are the vertices, edges and faces of the
    octahedron $`\Delta(2,4)`$; the quadrics are its three inner squares.
- *The chart at $`x_2`$.* Up to normalisation, $`a=-\langle AB14\rangle`$,
  $`b=\langle AB13\rangle`$, $`c=-\langle AB24\rangle`$,
  $`d=\langle AB23\rangle`$, $`ad-bc=\langle AB12\rangle`$, and
  $`\langle AB34\rangle=1`$.
  - So $`b=0`$ and $`c=0`$ are the light cones of $`q_{13}`$ and $`q_{24}`$.
  - The four lines and four planes through $`x_2`$ are coordinate
    subspaces. The edges are $`\{b=c=d=0\}`$ and $`\{a=b=c=0\}`$, the lines
    to $`q_{13}`$, $`q_{24}`$ are $`\{a=b=d=0\}`$, $`\{a=c=d=0\}`$, and the
    planes are $`\{a=b=0\},\{c=d=0\},\{b=d=0\},\{a=c=0\}`$.
  - No other stratum meets the chart: the subgroup $`t\mapsto(1,1,t,t)`$
    of $`T`$ scales $`a,b,c,d`$ by $`t`$, so every closed $`T`$-invariant set
    meeting it contains $`x_2`$.
- *The construction.* Blow up, in order:
  1. the six fixed points;
  2. the twelve lines;
  3. on every line, the closure of $`E_{\rm line}`$ intersected with the
     strict transform of the light cone of either endpoint (the two agree
     off the endpoints, because the two cones are tangent along the line);
  4. the eight planes.

  The quadrics are not blown up; the divisors already cross normally along
  them. Within each step the centres are disjoint when they are blown up,
  so their order does not matter. The result is invariant under $`S_4`$
  (permutations of $`Z_1,\dots,Z_4`$) and under the real structure, and is
  defined without chart choices once the order of the four steps is
  fixed. It is not minimal.
- *Result at $`x_2`$* (criteria fixed before the run). At $`x_2`$ the steps
  are star subdivisions at:
  - (1) $`(1,1,1,1)`$;
  - (2) $`(0,1,1,1),(1,1,1,0),(1,1,0,1),(1,0,1,1)`$;
  - (3) $`(0,1,1,2),(2,1,1,0),(1,2,0,1),(1,0,2,1)`$;
  - (4) $`(0,1,0,1),(0,0,1,1),(1,1,0,0),(1,0,1,0)`$.

  The checks:
  - Every star is an ordinary blow-up, and the fan is smooth after every
    step, with no repair: 28 cones on 17 rays.
  - Every cone lies on one side of the tie hyperplane. So the total
    transform of all six Plücker divisors, $`abcd\,(ad-bc)`$, has normal
    crossings. An internal review checked this independently in all 28
    charts with Gröbner bases.
  - The fan is invariant under the stabiliser of $`(12)`$ in $`S_4`$ and
    under $`b\leftrightarrow c`$.
  - The face $`w_a=0`$ is the edge fan above.
- *Globally.* The six charts $`\{\langle AB\,kl\rangle\ne0\}`$ cover
  $`G(2,4)`$, and they are $`S_4`$-equivalent. Each preimage is the toric
  variety of the same fan. So the space is smooth, and the boundary has
  normal crossings, everywhere.
- *The flop is gone.* The eight lines to $`q_{13}`$, $`q_{24}`$ are what
  remove it. Without them the plane centres meet, for example
  $`\alpha(1)\cap\beta(123)`$ is the line from $`x_2`$ to $`q_{13}`$. The
  result then depends on the order: four different fans over twelve
  orders, two of them not symmetric.
- *A recorded failure.* The first attempt did step 3 on the square edges
  only. It failed its pre-set criterion: four cones cross the tie
  hyperplane, where the strict transform is $`u_1-u_3`$, not normal
  crossing with $`b=0`$ or $`c=0`$. The reason is that the light cones of
  $`q_{13}`$, $`q_{24}`$ are tangent to that of $`x_2`$ along the lines
  joining them, just as the cones of $`x_2`$ and $`x_3`$ are tangent along
  the edge.
- *What it gives.*
  - $`z`$ extends to a regular map from the space to $`\mathbb P^1`$,
    because every cone lies on one side of the tie hyperplane.
  - $`z`$ varies along nine divisors at $`x_2`$, each a log pole. The other
    divisors have $`z`$ fixed at $`0`$, $`-1`$ or $`\infty`$. Only three of
    the nine meet the real Lorentzian slice: the soft divisor and the two
    edge divisors $`(0,1,1,2)`$, $`(2,1,1,0)`$. The divisors over the
    planes, the lines to $`q_{13}`$, $`q_{24}`$ and those points have no
    real points.
- *Scope.*
  - This new fan does not refine the 13-ray fan above; it replaces it.
    Results tied to particular cones of the old fan need re-deriving. The
    edge fan is unchanged.
  - Only the reduced four-dimensional space is resolved. There is no
    radial direction for $`D=4+2\eta`$.
  - The lines $`L_3`$, $`L_4`$ of GATE_6_GLOBAL Lemma N are not
    $`T`$-invariant and are not blown up. The divisor needs no repair
    along them, but if the chains need those blow-ups they come on top.
  - $`L_{12}`$ is the edge $`(1,2)`$: steps 2 and 3 give a smooth
    refinement of Lemma N's weighted blow-up there.
  - The lifts of the chains into this space are a separate question,
    not addressed here.

**Reality conditions.** Let $`Z_1,\dots,Z_4`$ be the momentum twistors of a
real light-like square, $`x_i=(Z_{i-1}Z_i)`$, and
$`h(Z,Z')=\lambda^\dagger\mu'-\mu^\dagger\lambda'`$. A line is a real point
of Minkowski space exactly when $`h`$ vanishes on it. Each $`Z_i`$ lies on
two real lines, so $`h(Z_i,Z_i)=0`$ and $`h(Z_i,Z_{i\pm1})=0`$; only
$`H_{13}=h(Z_1,Z_3)`$ and $`H_{24}`$ and their conjugates remain. For
$`A=Z_1+aZ_3+bZ_4`$, $`B=Z_2+cZ_3+dZ_4`$,

```math
h(A,A)=2i\operatorname{Im}(aH_{13}),\qquad h(B,B)=2i\operatorname{Im}(dH_{24}),\qquad h(A,B)=cH_{13}+\bar b\,H_{42}.
```

With twistors normalised so that $`H_{13}`$ and $`H_{24}`$ are real, the
line $`AB`$ is a real point exactly when

```math
a,\ d\in\mathbb R,\qquad c=-\frac{H_{42}}{H_{13}}\,\bar b .
```

The ratio is $`+1`$ for unit spinors when both diagonals are spacelike, so
$`c=-\bar b`$ and $`bc=-|b|^2`$: the real section has two real parameters
$`a,d`$ and one complex parameter $`b`$, whose modulus squared is
proportional to $`\rho`$ and whose phase is the remaining angle.
(`real_square_twistors`, `twistor_form`, `chart_of_real_point`; checked on
300 real points in each region.)

**The phase of $`b`$.** It is not the transverse angle exactly: at fixed
$`(\alpha,\beta)`$, $`b`$ is not linear in $`y_\perp`$ and $`|b|^2/\rho`$ is
not constant. It is so to leading order in the collinear scaling. With
$`y_\perp\sim\lambda`$, $`\alpha\sim\lambda^2`$ and $`\theta`$ varied over a
full turn, $`\arg b-\theta`$ varies by $`0.25,\,0.025,\,0.0025`$ at
$`\lambda=10^{-1},10^{-2},10^{-3}`$, and $`|b|^2/\rho`$ and
$`d/\lambda^2`$ tend to constants depending on $`\beta`$. So on the
exceptional divisor the phase of $`b`$ is $`\theta`$ up to a constant, and
$`(a,z,\theta)`$ are coordinates there; this is a numerical statement
about the leading order, not a proof.

## 4. The measure (exact)

With $`z_{\rm e}=-(|s|/q_1)\,w/(w+q_3)`$,

```math
\frac{dw}{w(w+q_1)(w+q_3)}
=\frac{1}{q_1q_3}\,d\log z_{\rm e}
+\frac{1}{q_1(q_1-q_3)}\Big[\frac{dw}{w+q_1}-\frac{dw}{w+q_3}\Big],
\qquad
z=\frac{z_{\rm e}}{1+w/q_1}.
```

The first term carries the collinear pole $`1/q_3`$. The second has no
$`1/q_3`$ and gives no collinear logarithm. On the range that matters
($`|w|\sim|q_3|\ll|q_1|`$) the factor $`1+w/q_1`$ tends to 1, so
$`d\log z_{\rm e}\to dL`$. Hence

```math
q_1q_3\,K_f(q_1,q_3)\;\longrightarrow\;-\int_{\gamma}f(L)\,dL
\qquad(q_3/q_1\to0),
```

where $`\gamma`$ is the image of the $`w`$ contour in the $`L`$ plane, with
corrections of order $`r\log(1/r)`$, $`r=|q_3/q_1|`$. The $`q_3`$ integral
$`\int dq_3/q_3`$ is a principal value across $`q_3=0`$, so the coefficient
of the collinear logarithm is the jump

```math
\big[q_1q_3K_f\big]_{q_3>0}-\big[q_1q_3K_f\big]_{q_3<0}
=-\int_{\gamma_{+}-\gamma_{-}}f(L)\,dL .
```

## 5. Which sheet (exact bookkeeping)

Each $`x_{0i}^2-i0`$ is continued from the spacelike region through the lower
half plane. Its argument is $`-\pi`$ when spacelike and $`0`$ when timelike.
Since $`s/t>0`$,

```math
\arg z=\pi\,(\tau_2+\tau_4-\tau_1-\tau_3),\qquad
\tau_i=\begin{cases}1,&x_{0i}^2>0\\0,&x_{0i}^2<0.\end{cases}
```

The argument can reach $`\pm2\pi`$: the Lorentzian contour leaves the
principal sheet. Treating $`F`$ as a function of $`z`$ on the principal
sheet with a choice of lip gives wrong, cutoff-dependent answers; this
bookkeeping is what makes the cutoff dependence cancel.

## 6. The four paths and the comparison chain

Near the cusp ($`\tau_4=0`$), as $`\rho`$ runs from 0 to its collinear
cutoff, $`|z|`$ starts at 1 (the cap) and ends at $`\Lambda=|s|/|q_1|`$. The
sequence of values of $`\arg z/\pi`$ is:

| Row | $`x_{01}^2`$ | $`x_{03}^2`$ | $`\arg z/\pi`$ along the path | Path in the $`L`$ plane |
| --- | --- | --- | --- | --- |
| 1 | $`-`$ | $`-`$ | $`1,\;0`$ | from $`i\pi`$ to small $`\vert z\vert `$ on $`\arg=\pi`$; then out to $`\log\Lambda`$ on $`\arg=0`$ |
| 2 | $`-`$ | $`+`$ | $`-1,\;0`$ | from $`-i\pi`$ to large $`\vert z\vert `$ on $`\arg=-\pi`$; then in to $`\log\Lambda`$ on $`\arg=0`$ |
| 3 | $`+`$ | $`+`$ | $`-1,\;-2,\;-1`$ | from $`-i\pi`$ to small $`\vert z\vert `$ on $`\arg=-\pi`$; small to large on $`\arg=-2\pi`$; in to $`\log\Lambda-i\pi`$ |
| 4 | $`+`$ | $`-`$ | $`-1`$ | from $`-i\pi`$ straight to $`\log\Lambda-i\pi`$ |

**Spacelike $`x_{01}^2`$ (inside the edge segment).** Let $`\gamma_\pm`$ be
the paths for $`x_{03}^2\gtrless0`$ (rows 2 and 1). Their difference
$`\gamma_+-\gamma_-`$ is one path from $`L=-i\pi`$ to $`L=+i\pi`$: out along
$`\arg=-\pi`$ past $`z=\infty`$, back along $`\arg=0`$ from large to small
$`|z|`$, past $`z=0`$, and in along $`\arg=\pi`$. The cutoff $`\Lambda`$ has
dropped out. Here "past $`z=0`$" and "past $`z=\infty`$" stand for the
arcs traced when the $`w`$ contour, displaced a finite distance into the
lower half plane, goes below the poles $`w=0`$ and $`w=-q_3`$; the path is
compact and lies in the strip $`|\operatorname{Im}L|\le\pi`$, where $`f`$ is
holomorphic. Define the two-chain

```math
\Sigma=\{\operatorname{Re}L>0,\ -\pi<\operatorname{Im}L<0\}
-\{\operatorname{Re}L<0,\ 0<\operatorname{Im}L<\pi\},
```

truncated by those arcs, each piece with its complex orientation. Then

```math
\partial\Sigma=(\gamma_+-\gamma_-)-\{L=i\phi:\ \phi\ \text{from}\ -\pi\ \text{to}\ \pi\},
```

and by Cauchy's theorem $`\int_{\partial\Sigma}f\,dL=0`$. Therefore

```math
\int_{\gamma_+-\gamma_-}f\,dL=i\int_{-\pi}^{\pi}f(i\phi)\,d\phi=2\pi i\,M[F],
\qquad
\big[q_1q_3K_f\big]_{q_3>0}-\big[q_1q_3K_f\big]_{q_3<0}=-2\pi i\,M[F].
```

The two endpoints of the path are the two lips of the cap $`z=-1`$.
$`\Sigma\times S^1_\theta`$ is the comparison chain on the fibre of $`E`$:
its boundary is the Lorentzian chain minus the unit-circle chain, relative
to the cap, and $`f\,dL`$ integrates to zero over that boundary.

**Timelike $`x_{01}^2`$ (the same null line outside the segment).** The
difference of rows 3 and 4 is a closed loop running around the strip
$`-2\pi\le\operatorname{Im}L\le-\pi`$. It bounds, $`f`$ is holomorphic
inside, and the integral is zero for every $`f`$.

**At a finite point of the edge.** The same analysis holds for any
$`0<\beta<1`$, not only near the cusp, once $`x_{04}^2`$ is given its edge
value $`t(1-\beta)`$: the path then starts exactly at $`z=-1`$ and the
contour is exactly the unit circle. Beyond the far cusp ($`\beta>1`$)
$`\tau_4`$ flips and the loop again closes up. Holding $`x_{04}^2`$ at $`t`$
instead moves the endpoints to $`|z|=1/(1-\beta)`$; this is a different
representative of the same class.

**What the comparison shows.** In the limit the difference
$`\gamma_+-\gamma_-`$ is a path from $`L=-i\pi`$ to $`L=i\pi`$ inside the
domain where $`f`$ is holomorphic. Any such path gives the same integral,
$`g(i\pi)-g(-i\pi)`$ with $`g'=f`$. The unit circle is one representative;
the actual image runs out towards $`z=0`$ and $`z=\infty`$. So the statement
is about the endpoints, the two lips of $`z=-1`$, and the sheet. It concerns
the $`z`$ fibre only.

**A global counterpart at $`D=4`$** (GATE_6_PROOF, "The Baikov frame",
Proposition S; reviewed internally).
- On the whole complement of the four cones,
  $`F(z)\,d^4x_0/\prod_ix_{0i}^2=d\big(P^{-1}\mathcal F(z)\,\eta_H\big)`$
  away from $`z=-1`$, with $`\mathcal F'=F/z`$.
  - $`\eta_H`$ is the closed invariant 3-form of the stabiliser of the
    square in the conformal group.
  - $`z=-1`$ is the pair of light cones of the two quadruple-cut points.
- So a compact cycle on which $`\mathcal F`$ is single-valued sees the
  weight only through $`\mathcal F`$ over $`z=-1`$.
- $`2\pi i\,M[F]=g(i\pi)-g(-i\pi)`$ is the combination of the two
  principal values. This is the global form of "the statement is about the
  endpoints".
- It says nothing about which combination the Lorentzian contour
  selects.

**Relation to the capped cycle.** The cycle of example 36 is
$`\{|a|=R\}\times\{z=e^{i\phi}\}\times\{\theta\}`$. The Lorentzian chain on
$`E`$ is $`\{a\ \text{real}\}\times\gamma\times S^1_\theta`$. The factor in
$`z`$ is identified above. The circle in $`a`$ is the residue at the cusp
$`a=0`$, which is the coefficient of the second logarithm from
$`\int da/a`$ (section 7); this identification of the $`a`$ factor is an
interpretation, not a proved equality of chains. (In the cusp-local model
it has since been made exact: the regulated segment in $`a`$ next to the
cusp is homologous, by the slit disc, to the circle divided by
$`e^{2\pi i\eta}-1`$; GATE_6_GLOBAL section 7.) The $`\theta`$ factor is the compact circle in
both. The overall constant, including the order-two quotient in $`\theta`$,
is fixed by $`F=1`$.

## 7. From the edge statement to the double pole

The edge statement gives the coefficient of the collinear singularity as
$`-2\pi i\,M[F]\,d\beta/(\beta(1-\beta))`$ on the segment, for any regulator
acting on the collinear invariant. The $`\beta`$ integral has a logarithmic
endpoint singularity at each cusp, which supplies the second pole. Near the
cusp $`x_2`$ the sector $`|q_1|\ll|q_3|`$ is the edge statement for the
adjacent edge, and the sum over the four sign quadrants tends to
$`2\pi i\,M[F]`$ in both sectors.

**Correction.** An earlier version of this section inferred a
$`\log^2`$ coefficient with a hard cutoff on the collinear invariants. That
is right only for weights bounded at $`z\to0,\infty`$. Where the two
invariants are comparable, growing weights produce cutoff-dependent terms
larger than $`\log^2`$; they are artefacts of cutting through the light
cones and are absent in an analytic regulator. See
[GATE_6_BOUNDS.md](GATE_6_BOUNDS.md), section 4. The double pole is
therefore defined in dimensional regularisation, where
$`L[F]/L[1]=M[F]`$ follows from the Mellin–Barnes evaluation of
[GATE_6_FUNCTIONAL.md](GATE_6_FUNCTIONAL.md) and Lemma 3 of GATE_6_BOUNDS.
What the present document adds is the reason: the circle is the image of the
real integration region at a light-like edge.

All four cusps, both edges at each, and all three real kinematic regions
are computed in GATE_6_BOUNDS section 2.

## 8. What is established and what is not

**Established by exact algebra (sympy) and explicit vectors.**

- The decomposition of section 2 and the edge value of $`x_{04}^2`$.
- The measure identity and the factorisation $`z=z_{\rm e}/(1+w/q_1)`$.
- The bracket dictionary of section 3 and the equality of the twistor and
  position-space cross ratios.

**Established numerically, to the stated accuracy.**

- The four sequences of $`\arg z`$ in section 6.
- The jump equals $`-2\pi i\,M[F]`$ at $`\beta=0.1,0.5,0.9`$ and vanishes at
  $`\beta=-0.3,1.4`$, to $`10^{-7}`$, for $`F=z^{0.3},z^{-0.6}, \log^2z+\pi^2,\log^3z`$.
- The quadrant sum equals $`2\pi i\,M[F]`$ in both collinear sectors, to
  $`10^{-7}`$; the error is of order $`r\log(1/r)`$ in the ratio $`r`$ of
  scales.
- With $`x_{04}^2`$ held at $`t`$ the contour is the circle
  $`|z|=1/(1-\beta)`$.

**Treated in [GATE_6_BOUNDS.md](GATE_6_BOUNDS.md).**

- The rate of the collinear limit (Lemma 1) and the effect of the exact
  fourth propagator (Lemma 2), both proved.
- All four cusps and all three kinematic regions (computed).
- $`\bar F^{(2)}`$ on its continued sheets: regular at $`z=-1`$ (proved
  exactly), and the edge chain gives $`-11\pi^4/15`$.
- The relation to dimensional regularisation, with a uniform bound on the
  regulated integral, and the failure of hard cutoffs for growing weights.
- The pinch surfaces: only the four edge segments.

**Constructed in [GATE_6_CONTOUR.md](GATE_6_CONTOUR.md).**

- An explicit global integration contour for every light-like square, with
  its properties proved by explicit constants, absolute integrability proved
  line by line, and the parametric representation of the regulated integral
  derived, including the contour-independence and limiting step.

**Not addressed.**

- $`F`$ is still an input computed from the Lorentzian integral. The
  geometry supplies the cycle, not the weight.
- The cycle is selected by the Lorentzian real structure and the Feynman
  $`-i0`$. These are physical inputs. They are not derived from positivity
  of the amplituhedron.
- The regulated complex cap of GATE_6_PROOF.md sections 2 to 5, with its rim
  collisions and detours, is bypassed, not resolved. This route never
  introduces that lift.
- The edge statement is not a step in the proof of the double pole. It
  explains the circle. The proof is in GATE_6_BOUNDS section 5 and
  [CUSP_LOCAL_MODEL.md](CUSP_LOCAL_MODEL.md): each cusp contributes a
  light-like triangle, whose regulated value for a general weight is an
  explicit integral along the path between the lips of $`z=-1`$, derived
  from the Lorentzian domain in section 8 of that document. Sections 9 to
  12 there carry this to the full integral: for spacelike diagonals and
  the integral taken as an iterated integral, the double pole $`4M[F]`$ is
  derived in position space for $`z^p`$ and for the benchmark weights.
- The three-loop value from the edge chain is, by Cauchy's theorem, the
  same number as the circle mean. It tests the continuation of
  $`\bar F^{(2)}`$ to its second sheet, not an independent quantity.
- Lemmas 1 and 2 are proved for weights of polynomial growth in $`L`$. The
  numerical checks with $`z^{0.3}`$ show the same rate but are not covered
  by those proofs.

## 9. Relation to the literature

A literature check (full texts of the papers below, and web searches)
compared four statements of these documents with what is published.
The equation numbers were then confirmed against the TeX sources of the
papers, quoted verbatim. Absence is "not found", not "does not exist". The
two-loop function is eq. (2.8) of arXiv:2112.06956; earlier versions of
these documents cited it as (2.23), which is its number in the HTML
rendering.

| Statement here | In the literature |
| --- | --- |
| The functional is the unit-circle mean, and the contour runs between the two lips of $`z=-1`$ | **Published.** arXiv:2112.06956 eq. (2.19) writes $`I[F]=\frac{1}{2\pi i}\oint dz\,F(z)/z`$ on a contour from just below to just above the real axis at $`z=-1`$, and eq. (2.20) the circle form. It is obtained by rewriting $`\sin\pi p/(\pi p)`$, which comes from Feynman or Schwinger parameters (arXiv:1301.0149 eqs. (4.6), (4.9), appendix A; arXiv:2112.06956 eqs. (2.12)–(2.18)). arXiv:2406.04294 eqs. (16), (17) express $`F`$ through a structure constant whose logarithmic derivative is the discontinuity of $`F`$ across the negative axis, and eq. (30) gives the cusp anomalous dimension as its value at 1 |
| The edge statement: the transverse integral at a null edge gives $`-2\pi i\,M[F]`$ on the segment and 0 on the rest of the line | **Not found.** The published derivations are Euclidean or parametric |
| $`\bar F^{(2)}`$ is regular at $`z=-1`$, with value $`11\pi^4/45`$ | **Partly.** arXiv:1911.10174 imposes finiteness at $`x=-1`$ as a boundary condition and expects no $`u`$-channel cut. An explicit statement of analyticity of the full two-loop function there, or the value, was not found. The value and the mean $`-11\pi^4/15`$ were confirmed from the independent expression in arXiv:2406.04294 |
| The rule for a class of weights, with hypotheses | **Stated, not proved.** arXiv:2112.06956 assumes "a branch cut on the negative real axis only" and extends linearly from $`z^p`$; arXiv:2605.28926 eqs. (6.2)–(6.3) repeats this. No growth hypotheses and no theorem were found |
| An explicit complex displacement of the real Minkowski domain | **Not found** for this integral. The published treatments Wick-rotate or work with parameters |
| Leading infrared divergences as integrals of residue forms over desingularised permanent pinches | **Conjectured**, "presented here as heuristic" and checked on examples, by Corradini, Vergu and Zhang (arXiv:2609.02300, September 2026). They use ordinary blow-ups, integer propagator powers and no cross-ratio weights. On the collinear (bubble) pinch the integration contour "from 0 to −1" is left open ("the ambiguity in the choice of contour reflects the multivalued nature of the leading divergent parts"). They give no comparison with the Feynman contour as chains, and no proof of regulator independence. For the four-point insertion with a weight $`F(z)`$ these documents prove the corresponding statement and fix the contour: the $`-i0`$ selects the path between the lips of $`z=-1`$ (CUSP_LOCAL_MODEL sections 8 and 12) |
| Which weights the rule needs: a pole of the weight in one of two quarter strips adds or subtracts its residue, and other sheets do not enter | **Not found** (CUSP_LOCAL_MODEL section 12, a check whose predictions were fixed before it was run) |
| The weights $`(1,1,2)`$: the weights on the tie plane $`w_d=w_b+w_c`$ are those whose divisor carries a log pole with $`z`$ as a coordinate, and the real structure selects $`(1,1,2)`$ | **The power counting is standard**: the collinear scaling, and regions from Landau equations and Newton polytopes (Gardi, Herzog, Jones, Ma and Schlenk, arXiv:2211.14845). The selection by the real structure, and the smooth symmetric resolution, were **not found** (section 3 above) |
| A uniform mass gives the same leading coefficient as dimensional regularisation | **Published in substance** at one loop (Alday, Henn, Plefka and Schuster, arXiv:0908.0684), and for the cusp anomalous dimension to three loops (Henn, Naculich, Schnitzer and Spradlin, arXiv:1001.1358). Checked here for the weight $`z^p`$ (GATE_6_BOUNDS section 4) |
| A chain-level comparison of the Lorentzian cycle with the cycle on the exceptional divisor | **Not found**, and not completed here either (GATE_6_PROOF section 6) |
| At $`D=4`$, $`F(z)\,w`$ is exact away from $`z=-1`$, with primitive $`P^{-1}\mathcal F(z)\,\eta_H`$ (GATE_6_PROOF, Proposition S) | **Not checked.** The closest known material is the d log form of the box integrand (Arkani-Hamed, Bourjaily, Cachazo and Trnka, arXiv:1012.6032), recalled by an internal review and not re-read |

Three works named in an outside assessment were not re-checked for this
table: Ceyhan and Marcolli on exceptional divisors and periods, Hannesdottir
et al. on Picard–Lefschetz theory with generic masses, and Berghoff and
Panzer on relative Picard–Lefschetz theory, which excludes divergent
integrals. They are general frameworks. None of them is cited for a
specific statement here.

So the circle between the lips of $`z=-1`$ is not a new observation. What
these documents add is a Lorentzian position-space origin for it, an
explicit contour, and hypotheses with a proof for the extension to a class
of weights.

**Where the five steps of an outside assessment stand.**

1. *The pinch.* The polar divisor fails to cross normally exactly on the
   collinear lines through the cusp, and these meet at the soft point. This
   is exact (section 3); the pinch surfaces are the edge segments
   (GATE_6_BOUNDS section 6).
2. *The weights.* They come from the tie plane of the Newton polytope, and
   the real structure selects $`(1,1,2)`$ (section 3). This is exact, at a
   generic point of the edge and at the cusp corner, where a smooth fan
   symmetric under the real structure resolves the divisor to normal
   crossings.
3. *The map.* $`E`$ has coordinates $`(a,z,\theta)`$, and the push-forward to
   $`z`$ is explicit (section 3; Proposition T‴ of GATE_6_GLOBAL).
4. *The form identity.*
   - At the level of functionals it is Theorem G of GATE_6_GLOBAL, and the
     edge statement holds with $`-2\pi i\,M[F]`$.
   - As chains it is open: GATE_6_PROOF section 6, conditions 1 and 2.
     Parts are done. In the cusp-local model the comparison is complete. For
     spacelike diagonals there is Proposition H, with the step from the
     contour to the end chain written without the regulator.
5. *The physical extraction.*
   - $`\Gamma^{(L)}=-\tfrac4LM_L`$, with the constant derived from the definitions at one loop and the
     $`1/L`$ imported ([NORMALISATION](NORMALISATION.md)), and the
     double pole $`4M[F]`$ is proved for dimensional regularisation.
   - A uniform mass gives the same leading coefficient at one loop.
   - Imported, not proved here: the Lagrangian-insertion identity, the
     finiteness of $`F`$, and the exponentiation of infrared divergences
     (GATE_6_BOUNDS section 4 states what a mass regulator would need at
     higher loops).

Not covered: the timelike diagonal as chains (GATE_6_GLOBAL section 7),
five points, and a review by a specialist.

**Normalisation.** $`\Gamma^{(L)}=-\tfrac4LM[\bar F^{(L-1)}]`$, with the constant derived from the definitions
in [NORMALISATION](NORMALISATION.md) (one loop by two routes; the $`1/L`$ from the imported scaling
$`\epsilon\to L\epsilon`$). arXiv:2112.06956 eq. (2.10) prints $`g\,\partial_g\Gamma=-2I[F]`$, a factor 4 below
its own eq. (1.2) and a misprint for $`-8`$. arXiv:2605.28926 eq. (6.4) has $`-8I(\mathcal F)`$, for $`\mathcal F=-F/g^2`$;
its eq. (2.30) misprints the sign of $`\mathcal F^{(0)}`$ and $`\mathcal F^{(1)}`$.

## 10. Reproduce

```bash
PYTHONPATH=src pytest -q tests/test_gate6_closure.py
PYTHONPATH=src python -m examples.lorentzian_cusp_contour
```
