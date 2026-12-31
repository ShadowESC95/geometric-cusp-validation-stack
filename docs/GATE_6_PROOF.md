# Gate 6 contour identity

**Status.** The four-point benchmark is reproduced through two loops. The
global identity between the independently constructed weighted-divisor chain
and the Lorentzian Feynman chain remains open. The scope, baseline, and commands
for the completed suite are recorded in [benchmark validation](BENCHMARK_VALIDATION.md).

**Update 2.** [GATE_6_GLOBAL.md](GATE_6_GLOBAL.md) proves that, pushed
forward to $`\log z`$, the leading infrared term of the Lorentzian cycle
and four copies of the geometric cycle define the same functional on
holomorphic weights, at every light-like square. For the integral over
the contour it gives no comparison chain, and items 1 and 2 of section 6
remain open as stated. Its section 7 gives a comparison chain in the
cusp-local model, in position space and without the capped lift: there
the reduced Lorentzian chain is homologous to a regularised chain whose
leading part is a compact chain around the two exceptional divisors with
the period of the capped cycle at $`\eta=0`$. For the full integrand,
with the transverse angle integrated, the keyhole chain of an edge piece
in tubes around the edge and around the next edge is homologous to three
regularised local chains at the corners plus chains with one circle or
none; the compact chain at the near end is a tube over the cycle of
example 36; and the three corner terms account for the whole double
pole of the edge piece. Away from the tubes the chain is treated one
divisor at a time, with the circle of the keyhole kept where it cannot
be shrunk (GATE_6_GLOBAL Propositions R and R′, written out in full
and reviewed), and
the faces reproduce the exact single pole of the edge piece. With
spacelike diagonals and $`0<\eta<\tfrac12`$ the passage from the
contour to the keyhole chain is a homology in the sense of GATE_6_GLOBAL
Proposition H: a homology at fixed $`\varepsilon`$ relative to the edges
and the null lines through the cusps along $`p_1`$, then
$`\varepsilon\to0`$ on the integrals (reviewed, with corrections). Its
Lemma H4, the integrability of the end chain at $`\varepsilon=0`$, is now
proved region by region and reviewed, with corrections. The step from
the contour to the end chain is also written at $`\varepsilon=0`$
directly: Stokes' theorem on the swept chain with tubes cut out around
the edges and the null lines, whose face integrals tend to zero along
sequences of radii (GATE_6_GLOBAL, Lemmas H5, H5′ and Proposition H at
$`\varepsilon=0`$; reviewed internally twice, corrections applied; the
faces next to the cusps by Lemmas H5″ and H7, reviewed internally twice).

In terms of section 6 below: condition 2 asks for a comparison chain of
this kind, with control of the periods of its relative faces. In
position space and with spacelike diagonals a partial one is
constructed:

- from the contour to the end chain at $`\varepsilon=0`$, with tubes
  around the edges and the null lines whose face integrals tend to zero
  along sequences of radii (the relative faces lie in the polar divisor,
  where the form is not defined; what is shown is that the tube-face
  integrals tend to 0);
- from the end chain to the keyhole chain, slice by slice.

What is still missing is listed, item by item, in the ledger at the end
of section 6 ("What is missing for condition 2 with spacelike
diagonals"). In short:
- the keyhole chain is absolutely integrable (Lemma S′), but the passage to
  the later keyholes is not yet one chain;
- the contour and the keyhole chain are one class (Theorem L), whose
  regularisation is unique (Lemma C);
- the reduced chains lift to the complement (Lemma P), but the steps proved
  as identities of integrals still need chain-level versions;
- the tameness of the remainder is given by Lemma W and Propositions W
  and W′, for its solid chains and its faces. Six rows of W′ are argued
  rather than checked. The
  statement for $`\eta\ne0`$ is open.
- in twisted homology of the Baikov space the target of section 6 holds
  as a statement about classes, for the weight $`z^p`$, under one
  hypothesis on the tube families (section 6, *The Baikov frame*, part 13,
  Theorem C); the hypothesis is open, and as stated it is not well posed
  at the near ends, whose tail chains meet the far propagator's divisor
  (run 37). Without it the leading coefficient is fixed where
  $`\dim H^4(0)=5`$ (part 13, Proposition T\*), which parts 16 and 18 prove at
  every spacelike square for $`p=\pm\tfrac14,\pm\tfrac13`$ and for all but finitely many $`p`$
  modulo 1.

An internal review of the whole assembled argument (run 41, end of section 6) found three pieces missing: the decomposition with
tube-local corner chains, the target as an identity of chains, and complex base points in one chart. All three are now supplied.
The third is Lemma Q′. The first two are Proposition CH (GATE_6_CHAIN.md): the contour is the six corner tori with explicit
coefficients, plus a remainder with at most a simple pole, plus a boundary. It is proved for every square with $`\tfrac14\le T\le4`$, $`z^p`$ and both diagonals spacelike, conditional on the internally reviewed results that page lists
(reviews 44, 47 to 51 and 54 to 57). It is an identity of chains, not yet condition 2: see *Proposition CH and what is left of condition 2* at the end of section 6.

With a timelike diagonal it is not supplied. The end field is now continuous, and the region $`(-,+)`$
reduces to $`(+,-)`$ (GATE_6_GLOBAL section 7, Lemmas H6′ and MP). So condition 2 remains
open as stated. Condition 1 concerns the capped lift of sections 2 to 5,
which the position-space route does not use, and nothing has been done
on it. Under the amendment adopted at the end of section 6, the gate can
also close through condition 2 alone, by a chain that meets condition 1's
analytic standards; that has not happened.

**Update.** [GATE_6_CLOSURE.md](GATE_6_CLOSURE.md) compares the two chains by
a different route, in position space at a light-like edge, without the
regulated complex cap used below. It does not resolve the rim collisions of
sections 2 to 5; it avoids introducing that lift. Read its section 8 for the
level of rigor.

## 1. Scalar identity established by the benchmark

Use $`\bar F^{(0)}=-1`$ and $`\bar F^{(1)}=\log^2 z+\pi^2`$, with the principal
logarithm on the open unit-circle arc $`-\pi<\phi<\pi`$, $`z=e^{i\phi}`$.
For loop order $`L`$, write $`M_L=(2\pi)^{-1}\int_{-\pi}^{\pi} \bar F^{(L-1)}(e^{i\phi})\,d\phi`$. Then $`M_1=-1`$ and $`M_2=2\pi^2/3`$,
the latter from integrating $`\pi^2-\phi^2`$. With $`\mathcal I[F]`$ the circle mean of
$`F=g^2\sum_Lg^{2L}\bar F^{(L)}`$ (the normalisation of arXiv:2112.06956 eq. (2.4)) and $`g\partial_g\Gamma=-8\mathcal I[F]`$,
$`\Gamma^{(L)}=-4M_L/L`$. [NORMALISATION](NORMALISATION.md) derives the constant from the definitions and compares
the conventions of [Arkani-Hamed, Henn, Trnka, arXiv:2112.06956](https://arxiv.org/abs/2112.06956) and
[Dixon et al., arXiv:2605.28926](https://arxiv.org/abs/2605.28926). An earlier version of this sentence quoted the
latter's (6.3) and (6.4) with the functions of its (2.30). Read literally that gives $`+4M_L/L`$, because (2.30)
misprints the sign of that paper's $`\mathcal F=-F/g^2`$. The code always computed $`-4M_L/L`$.

The weighted-divisor construction in [example 36](../examples/weighted_boundary_cycle.py)
uses radial-last orientation and a quotient fiber whose lift traverses half
the phase circle before the order-two identification. Its oriented factor is
$`+1`$. The CD period with the circle integrated first is independently
$`4\int_0^1\log u/(u-1)\,du=2\pi^2/3`$, by expansion of $`(1-u)^{-1}`$
and termwise integration. The bound on the reduced seam excision justifies
that calculation. These are scalar results in the stated contour and
normalization. The original finite CD numerator and loop normalization come
from the combined Lorentzian integral.
[Arkani-Hamed, Henn and Trnka, arXiv:2112.06956, Eqs. (2.30)–(2.34)](https://arxiv.org/abs/2112.06956)

## 2. Transverse obstruction to integrating the meridians separately

The diagonal band of [example 60](../examples/cd_diagonal_meridian_band.py) is
the coefficient of $`dt`$ at $`t=y/x=1`$. The following local calculation
extends the analysis off the diagonal. It uses the scaled density from
[example 58](../examples/cd_remote_meridian_period.py) and the same cap radius
$`R=0.06=3/50`$. Set

```math
Q=e^{i\pi/4},\quad H=1-(1+Q)s,\quad x=\epsilon A\lambda,\quad
K=k/R=5/2+\sqrt\lambda\,u,\quad J=-1+(1-t)K.
```

Here $`0\le s\le1`$, $`0<A\le1-s`$, and the base cap has $`|k|\le1`$.
At $`\epsilon=0`$ **after scaling**, the regulated polar equation in $`K`$ is

```math
N(K)=H[-1+(1-t)K]+\frac{i}{\lambda}(K-5/2)^2=0.
```

Multiplying by $`\lambda/i`$ makes the quadratic monic. With $`b=1-t`$, its
discriminant is $`\Delta=-\lambda H[\lambda H b^2+i(4-10b)]`$ and its root
center is $`K_c=5/2+i\lambda Hb/2`$. Set $`s_*=1/(1+\Re Q)=2-\sqrt2`$ and
$`a=\Im(Q)s_*=\sqrt2-1`$, so $`H(s_*)=-ia`$. At a double root, with
$`b\ne0`$,

```math
\lambda a b^2=4-10b,\qquad K_c=\frac{2}{b}-\frac52.
```

Taking $`K_c=\pm1/R`$ puts the double root on the rim. The resulting values
are $`t=103/115\approx0.895652174`$ and $`t=97/85\approx1.141176471`$, both
within the transverse interval used in example 57. In both cases
$`\lambda=(R^{-2}-25/4)/a\approx655.526044`$. In contrast, the simultaneous
diagonal rim crossings in example 52 occur at distinct roots. At either
transverse double root, $`J=1-5b/2\ne0`$, and $`K_c`$ differs from the base
and frame punctures $`0,1,5/2`$.

### Persistence and absolute integrability

Fix an interior $`A`$, for example $`A=1/4`$. Near either rim collision the
three real equations (real and imaginary parts of the discriminant and
$`R^2|K_c|^2-1=0`$) have independent derivatives in $`(s,\lambda,t)`$.
Indeed, at the displayed solution the real part of
$`\lambda H b^2+i(4-10b)`$ has nonzero $`s`$ derivative and zero
$`\lambda,t`$ derivatives. At $`s=s_*`$ its imaginary equation has nonzero
$`\lambda`$ derivative $`-ab^2`$. Along that discriminant-zero curve the
rim equation has derivative $`2R^2K_c\,dK_c/dt\ne0`$. The quadratic in
[example 58](../examples/cd_remote_meridian_period.py) is smooth near these
points at small finite $`\epsilon`$ with nonzero leading coefficient. The
implicit function theorem therefore gives nearby rim collisions at small
positive regulator and under small changes of $`A`$.

Write the local slice density as $`f(K)/[(K-K_+)^3(K-K_-)^3]`$ with analytic
$`f`$ and $`f(K_c)\ne0`$. This follows from the density in example 58 after
the linear change to $`K`$, since $`J\ne0`$ and the base factors are nonzero.
With $`d=K_+-K_-`$, the residue at $`K_+`$ is
$`6f(K_+)/d^5-3f'(K_+)/d^4+f''(K_+)/(2d^3)`$. The residue at $`K_-`$ has
the opposite leading term. Therefore a single residue has magnitude bounded
below by a constant times $`|\Delta|^{-5/2}`$ near the collision. The common
factor $`\epsilon A`$ from $`dx`$ is nonzero at fixed positive regulator.

Use local real coordinates $`(\Re\Delta,\Im\Delta,\rho)`$, where
$`\rho=R^2|K_c|^2-1`$. For an angular sector of $`\Delta`$ where the split
has nonzero radial component, $`|\rho|<c|\Delta|^{1/2}`$ with a sufficiently
small $`c>0`$ puts one root on each side of the rim. The Jacobian in these
coordinates is nonsingular. Writing $`r=|\Delta|`$, a lower bound for the
absolute residue integral over this region contains
$`\int_0^\eta r^{-5/2}r\,r^{1/2}\,dr=\int_0^\eta dr/r`$.
The ordinary absolute integral of the isolated one-root contribution thus
fails near the rim collision. The coefficient of the full chain, including
the rim and transported contour, is undecided by this estimate. A grouped
contour around the two roots has a smooth period locally, since the enclosing
loop can be held off all poles even at coincidence. Its boundary relation to
the physical contour must still be specified.

## 3. Local rim detours through a double root

Let $`p=(\lambda,t,A,s)`$ and let $`p_*`$ denote an interior auxiliary slice of
either collision in section 2. Work in the $`K`$ plane and give the disk
$`D_R=\{|K|\le R^{-1}\}`$ its complex orientation. Choose a closed disk $`E`$
centered at the collision point $`K_*`$, small enough to miss $`0,1,5/2`$ and
to meet the rim transversely at two points. On a compact neighborhood of
$`p_*`$ and for all sufficiently small $`\epsilon\ge0`$ in the scaled variables,
both regulated roots stay strictly inside $`E`$. This follows by continuity of
the monic quadratic coefficients, or by applying Rouché's theorem on
$`\partial E`$ at the double root. The boundary of $`E`$ can stay fixed.

The boundary of $`D_R\cup E`$ detours outside the original rim and includes
both roots. The boundary of $`D_R\setminus\operatorname{int}E`$ detours inside
the rim and excludes both roots. Keep every original base and frame hole
in the two chains. The outer detour uses the arc of $`\partial E`$ outside
$`D_R`$ counterclockwise. The inner detour uses the arc inside $`D_R`$
clockwise. Write the resulting oriented rim cycles as $`C_{\mathrm{out}}`$
and $`C_{\mathrm{in}}`$. Their difference, as one-chains, is
$`C_{\mathrm{out}}-C_{\mathrm{in}}=\partial E`$ counterclockwise.

At a parameter point where the original rim avoids the roots, let $`S`$ be
the set of roots in $`D_R`$ and $`S^c`$ the remaining roots in $`E`$. Write
$`M_J`$ for the sum of counterclockwise meridians around the roots in $`J`$,
with $`M_\varnothing=0`$. The punctured regions $`E\cap D_R`$ and
$`E\setminus D_R`$ supply the respective homologies

```math
C_{\mathrm{rim}}-C_{\mathrm{in}}\sim M_S,\qquad
C_{\mathrm{out}}-C_{\mathrm{rim}}\sim M_{S^c}.
```

Indeed the positive rim arc occurs in the first region and the negative
rim arc in the second. After subtracting the included meridians, each
difference bounds its region in the complement. These formulas cover each
single-root side where the rim contains one root, and give the periods with
the orientation fixed. For instance, transporting the original rim to the
outer detour adds the meridian of the excluded root. Summing the two
relations yields the pair contour. Each detour extends through the
collision with no pole on its path. The individual meridian terms from the
original rim can be singular even though their grouped sum extends.

### The grouped period and its regulator bound

Write the sliced form in the orientation of example 58 as

```math
\omega_\epsilon=\frac{4QJ^2}{(1+x)(1+tx)K(1-K)N_\epsilon(K)^3}
\frac{dK}{2\pi i},
\qquad N_\epsilon(K)=HJ+i(u+hP_0)^2,
\quad u=\frac{K-5/2}{\sqrt\lambda},\quad h=\epsilon\sqrt\lambda.
```

Here $`P_0`$ is the affine function of $`K`$ from example 58, with no
singularity on $`E`$. On the compact product of the parameter patch and
$`\partial E`$, $`N_\epsilon`$ is uniformly bounded away from zero after
shrinking the patch and regulator interval. The base factors are also
bounded away from zero. Consequently the grouped period
$`G_\epsilon(p)=\oint_{\partial E}\omega_\epsilon`$ is bounded and smooth in
the real parameters and regulator, even through the double root. For a
fixed compact patch $`V`$ of the $`p`$ variables, the difference of the two
detour periods is therefore

```math
\epsilon\int_V A\,G_0(p)\,d\lambda\,dt\,dA\,ds+O(\epsilon^2).
```

This is from $`dx=\epsilon A\,d\lambda`$ modulo $`dA`$ at fixed regulator.
The error follows from the uniform bound on the first regulator derivative
on the fixed loop. The estimate applies to the local detour difference.

At $`p_*`$ and $`\epsilon=0`$ in the scaled variables,
$`N_0(K)=i(K-K_*)^2/\lambda_*`$. The rational form has no residue at
infinity, and its only poles outside $`E`$ are the base poles at $`K=0,1`$.
Taking the negative sum of those residues gives

```math
G_0(p_*)=4iQ\lambda_*^3\left(\frac{t_*^2}{(1-K_*)^6}
-\frac{1}{K_*^6}\right).
```

At $`K_*=+50/3`$ this is approximately $`-6.052350324174+6.052350324174i`$.
At $`K_*=-50/3`$ it is approximately $`3.045968993180-3.045968993180i`$.
Direct circle quadrature of the existing slice density agrees with the
remote-residue formula to within $`3\times10^{-14}`$ at the two limiting
collisions and at nearby continued collisions for
$`A=1/4`$, $`\epsilon=10^{-7},10^{-6}`$. Thus the local two-detour ambiguity
has a bounded, generally nonzero coefficient at order $`\epsilon`$, and
its period vanishes as $`\epsilon`$ tends to zero on this compact patch.

The two detours differ topologically in the regulated divisor complement
at positive regulator. The original rim and the meridians specify the
local relation above. The Lorentzian $`i0`$ prescription still has to
select the detour and its attachments on the parameter boundary. A change
of detour over a parameter subregion carries an interface chain with the
pair-meridian boundary, so the local period bound alone does not identify
the full relative cycle.

## 4. Physical prescription with fixed affine Feynman weights

In the finite frame of [the regulated parameter integral](../examples/finite_cross_ratio.py),
set the fifth homogeneous weight to one. Hold the four remaining weights
$`a_1,\dots,a_4`$ fixed and define $`\ell=K-5/2`$, $`P=1+\sum_j a_j`$. This
uses a different slicing from sections 2 and 3, which keep $`(\lambda,t,A,s)`$
fixed while varying $`K`$. In the fixed-weight slicing, the coefficients of
the terms linear in $`a_j`$ are

```math
(p_1,p_2,p_3,p_4)=\left(1+\frac{3}{2\ell},-1-\frac{5}{2\ell},
-\frac{2}{\ell},\frac{2}{\ell}\right).
```

Thus the affine Feynman denominator with the original regulator is exactly

```math
F_\epsilon(\ell)=C+\frac{L}{\ell}-i\epsilon P^2,
\quad C=2(a_1a_3-a_2a_4)+a_1-a_2,\quad
L=\tfrac32a_1-\tfrac52a_2-2a_3+2a_4.
```

For positive real weights, $`P>0`$. If $`L\ne0`$, the unique finite base zero
at $`\epsilon>0`$ is simple and lies at

```math
\ell_\epsilon=-\frac{L}{C-i\epsilon P^2},\qquad
\Im\ell_\epsilon=-\frac{\epsilon LP^2}{C^2+\epsilon^2P^4}.
```

At a real zero $`\ell_0=-L/C\ne0`$, the displacement to first order is
$`i\epsilon P^2/F_0'(\ell_0)`$, with $`F_0'(\ell_0)=-L/\ell_0^2`$.
The oriented real path through that point consequently passes above the
pole for $`L>0`$ and below it for $`L<0`$. For example, fixed weights
$`(1,1/2,1/4,1/4)`$ give $`K_0=13/6`$ and
$`\lim_{\epsilon\downarrow0}\Im K_\epsilon/\epsilon=-4`$. Fixed weights
$`(1/4,1/2,1/4,1/2)`$ give $`K_0=19/10`$ and the slope $`+6`$.
Both zeros are on the real frame side $`\ell<0`$. When $`L=0`$, the
denominator is independent of $`K`$ off the frame and has no finite zero
on this positive-weight slice at $`\epsilon>0`$. When $`C=0`$ and $`L\ne0`$,
the zero tends to infinity as the regulator is removed.

### Relation to the rotated ray and the two rim detours

For real $`\ell<0`$, keep $`a_1,a_2,a_3`$ positive and rotate
$`a_4=r e^{i\theta}`$ through $`0\le\theta\le\pi/4`$ at fixed $`r>0`$.
Write $`P=P_*+c+id`$, where $`P_*=1+a_1+a_2+a_3>0`$,
$`c=r\cos\theta`$, $`d=r\sin\theta`$, and $`c\ge d\ge0`$.
The imaginary part of the regulated denominator along the rotation is

```math
\Im F_\epsilon=(2/\ell-2a_2)d-\epsilon[(P_*+c)^2-d^2]<0.
```

This gives a pointwise pole-free connection to the rotated ray on the real
frame side. It transports the local sign of the Lorentzian prescription.
The outer base poles and the frame puncture remain excluded from this
local comparison.

The two collisions in section 2 are in the moving-weight slicing. In the
resolved chart $`w=A\ell/x`$, the affine weights obey $`a_1=-x/\ell`$
and $`a_3=BJ/[2(1+x)w]`$, $`a_4/Q=sJ/[2(1+tx)w]`$, with
$`B=1-A-s`$. At the positive limiting rim point, $`\ell>0`$ forces
$`a_1<0`$ along the real cap with $`x>0`$. At the negative limiting rim
point, $`w<0`$ and $`J=1-5(1-t_*)/2>0`$ force $`a_3<0`$ and
$`a_4/Q<0`$ in the auxiliary interior. The strict signs persist on
nearby real cap points. The positive rotated ray does not directly meet
those real cap neighborhoods. Accordingly the fixed-weight sign rule
gives the physical local bypass on its own slice, while assigning
$`C_{\mathrm{in}}`$ or $`C_{\mathrm{out}}`$ requires a comparison that
also transports the weights and the relative faces. A fixed infinitesimal
imaginary shift of the base coordinate contributes $`\Im F_0`$ with sign
set by $`F_0'`$, which changes between the two positive-weight examples.
It cannot reproduce the sign of $`-i\epsilon P^2`$ on both examples.

## 5. Local transport through the positive-weight vertex

There is a local comparison that moves the weights at fixed base
coordinate. Start with a compact slice of the positive rotated ray in
section 4 and scale its four affine weights to zero, keeping $`a_5=1`$.
On the real frame side $`\ell<0`$, the imaginary-part inequality in section 4
continues to hold, including at the vertex where $`F_\epsilon=-i\epsilon`$.
At the vertex the base path can move in the punctured base chart while
the denominator remains $`-i\epsilon`$. This moves a local path from the
real frame side to the rim patch, with the base and frame punctures avoided.

In that rim patch, let $`a_j^{\mathrm{cap}}(K)`$ denote the affine weights of
the moving-weight chart, with $`x=\epsilon A\lambda`$. Take the explicit
interpolation $`a_j=q a_j^{\mathrm{cap}}(K)`$, $`0\le q\le1`$. The cap
weights are $`O(\epsilon)`$ on the patch. More explicitly they are

```math
(a_1,a_2,a_3,a_4)^{\mathrm{cap}}
=\frac{\epsilon\lambda}{\ell}
\left(-A,-At,\frac{BJ}{2(1+x)},\frac{QsJ}{2(1+tx)}\right),
\qquad B=1-A-s.
```

The exact cap identity $`F_0=C_0 H/A`$, with
$`C_0=p_1a_1+p_2a_2=-xJ/\ell^2`$, gives the linear contribution in these
weights up to $`O(\epsilon^2)`$. Thus along this interpolation

```math
\frac{F_\epsilon(q a^{\mathrm{cap}})}{\epsilon}
=-i-q\frac{\lambda HJ}{\ell^2}+O(\epsilon).
```

The estimate is uniform on any compact patch separated from the frame
and on $`0\le q\le1`$. At either limiting rim collision $`K_*=\pm R^{-1}`$,
use $`H=-ia`$, $`a=\sqrt2-1`$, and
$`\lambda aJ=\ell^2-(K-K_*)^2`$. The scaled denominator becomes

```math
-i\left[(1-q)+q\frac{(K-K_*)^2}{\ell^2}\right].
```

For real $`K`$ near $`K_*`$, its imaginary part is strictly negative on
each closed interval $`0\le q\le q_0<1`$. The sign survives at sufficiently
small positive regulator and sufficiently small perturbations of the
collision parameters. At $`q=1`$, use the fixed local detour boundary of
section 3. This is a deformation of a local path. Scaling the weight
coordinates to the vertex also collapses the corresponding integration
directions, so the homotopy's lateral faces must be retained when making
a comparison of full chains.

### Which roots lie inside during this transport

Let $`c=5/2`$. After clearing $`\ell^2`$, the limiting polynomial along the
interpolation is proportional to

```math
(1-q)(K-c)^2+q(K-K_*)^2.
```

For $`0<q<1`$ its two roots lie on opposite sides of the real axis at

```math
K=(1-q)c+qK_*\ \pm\ i\sqrt{q(1-q)}(K_*-c),
\qquad |K|^2=(1-q)c^2+qR^{-2}<R^{-2}.
```

Both roots approach the rim from its interior in this scaled transport.
Continuing the rim locally while keeping both enclosed leads to the outer
detour $`C_{\mathrm{out}}`$ from section 3. The calculation identifies that
detour for this vertex-based path. It does not assert that every transport
of the physical cycle has the same relative boundary. At $`q=0`$, the
cleared polynomial has a double zero at $`K=c`$, but the actual denominator
is constant. Tracking the pair all the way from the vertex must therefore
account for the frame puncture, where this normalization changes the
winding. At positive regulator, continuity also preserves strict interior
root placement on compact subintervals of $`0<q<1`$ for this family. The
endpoints require the frame and rim charts. Exact polynomial identities
and finite-regulator evaluations on both patches check these statements.

## 6. Conditions for closing Gate 6

1. **Construct and control the regulated comparison through the rim
   collisions.** Fix a common prescription and cutoff chain for the capped
   lift and the Lorentzian integral. Section 3 gives both local rim detours,
   their signed meridian relations, and the bound on their period difference.
   Section 4 fixes the local prescription on the original weight slices and
   connects it to the rotated ray. Section 5 supplies a local vertex-based
   transport and its rim detour. Determine the frame and lateral boundary
   terms and whether the transport extends to the physical cycle. Extend
   control to the remaining transverse domains and their endpoints, together
   with the auxiliary and base/frame faces. Specify the order of regulator
   removal and other cutoff limits and justify any interchange. Example 60
   gives a diagonal check for this construction.
2. **Establish the oriented global identity or exhibit its obstruction.**
   Put the geometric and Feynman cycles in a common resolved complement of
   the regulated polar divisor with explicit relative boundary data. Give a
   comparison chain whose oriented boundary is their difference modulo the
   agreed relative faces, and control the periods of those faces. If the
   identity fails, identify the surviving relative class and compute its
   contribution in the normalization of section 1. A matching scalar number
   in the absence of this boundary calculation does not close the gate.

### The target in twisted homology, and a ledger of the chain

*The target.* For generic $`\eta`$ (and $`p`$), work in regularised twisted
homology of the complement of the polar divisor. There the cycle of a
segment against $`\beta^\eta`$ is $`(e^{2\pi i\eta}-1)^{-1}`$ times a circle
plus the rest of the segment (Aomoto–Kita; GATE_6_GLOBAL Theorem T). For
spacelike diagonals, condition 2 then asks for

```math
[\Sigma]=\sum_{\text{near ends}}\frac{[T_c]}{(e^{2\pi i\eta}-1)^2}
+\sum_{\text{far ends}}\frac{[T^{(1)}_c]+[T^{(2)}_c]}{(e^{4\pi i\eta}-1)(e^{2\pi i\eta}-1)}+[R],
```

with these ingredients:
- $`T_c`$ is the tube over the geometric cycle at the cusp $`c`$.
- $`T^{(1)}_c`$ and $`T^{(2)}_c`$ are the two corner tori at the far end of
  an edge piece.
- $`R`$ is a sum of chains with at most one regularised circle, whose
  periods have at most a simple pole at $`\eta=0`$.
- All of this holds modulo relative faces whose periods tend to zero.

The double pole, $`4M[F]`$, is the image of the first two terms. Without
this form the comparison would be an identity of integrals presented as one
of chains, which the gate excludes.

*The size of the space, and the double pole on a basis*
(`geocusp.twisted_basis`; criteria fixed before each run).

- *Dimension 3.* In Baikov variables $`z_i=x_{0i}^2`$ the integral is
  $`\int d^4z\,G^{\gamma}\prod_iz_i^{\beta_i}`$, with $`G`$ the Gram
  determinant and $`\gamma=(D-5)/2`$. The master function has 3 critical
  points on $`\{G\prod z_i\ne0\}`$, in all four draws (the prediction, 3,
  was fixed before the run). That is the signed Euler characteristic, and
  the dimension of the twisted cohomology for non-resonant exponents.
  - For the exponents of $`z^p`$ non-resonance holds when $`p`$ and $`\eta`$
    are not integers. An internal review computed the GKZ facet values
    ($`\nu_i=1\pm p`$, $`|\nu|-D/2=2-\eta`$, and $`\eta`$ on the four
    collinear facets), the normalised volume (3) and Newton
    non-degeneracy.
  - The resonance sits at $`\eta=0`$, on the collinear facets: the
    divisors over the edges. The count alone cannot see it; it is 3 there
    too.
- *The double pole for every power.* In the one-fold Mellin–Barnes form of
  the box with indices $`(1+q,1-q,1+q,1-q)`$, the only pinch as
  $`\eta\to0`$ is between $`w=q-1`$ and $`w=q-1+\eta`$, both double poles.
  Its residue gives the double pole $`4M[z^q]`$ for every $`q`$, in one
  normalisation. The Lorentzian period equals this function for
  $`|\operatorname{Re}q|<1-\eta`$, $`0<\eta<\tfrac12`$ (the box identity,
  CUSP_LOCAL_MODEL section 13, consequence 2), so this is its continuation. Numerically,
  $`q=p-2,\dots,p+2`$ agree to $`10^{-11}`$.
- *A basis.* $`z^{p-1}w`$, $`z^pw`$ and $`z^{p+1}w`$ are independent: closing
  the contour splits each period into three local behaviours at
  $`T/S=0`$, and the $`3\times3`$ determinant does not vanish (stable
  between 30 and 60 digits).
  - The first criterion of this test failed: the determinant over the
    product of the column norms was $`6\times10^{-8}`$ and
    $`7\times10^{-13}`$. It falls like $`\eta^5`$ whatever the rank,
    because the columns grow like $`\eta^{-3}`$. The failure is recorded,
    and the second criterion was fixed before its run.
- *What this gives.* The double-pole identity $`4M[F]`$ holds for the three
  weights of a basis of the twisted cohomology for $`\eta\ne0`$.
  - For $`z^{p\pm1}`$ this goes beyond Theorem G. Their Lorentzian
    integrals diverge, so they are not in its class of weights.
  - It is still an identity of numbers, weight by weight. It does not
    extend by linearity: $`M[F]`$ is defined for forms $`F(z)w`$ only.
  - At the double pole the three identities are one: at $`\eta=0`$ the
    three forms span a single class (*The Baikov frame*, below, with the
    pole bound of its part 6).
- *What it does not give: a statement about classes.* That needs a map
  from the position-space chains to the Baikov space, the tube as a twisted
  cycle for $`\eta\ne0`$, and a frame of cycles that stays a basis at
  $`\eta=0`$. The first two are now given; the third fails for this basis
  of forms (*The Baikov frame*, below).
- Reviewed internally. The review re-derived the formula, checked it
  against Feynman parameters to $`10^{-12}`$, and corrected the scope as
  stated here.

*The Baikov frame* (`geocusp.twisted_basis`; run 9, criteria fixed before
each run).

1. *The map from position space.* Lemma P's reduced space
   $`Z=\{(x_\parallel,\sigma)\}`$ (GATE_6_GLOBAL) is the Baikov space.
   - With the square of the code ($`x_2=0`$, $`s=-1`$, $`t=-T`$) and
     $`x_\parallel=\alpha p_1+\beta p_2+\kappa e_1`$, the map
     $`z_i=(x_\parallel-x_i)^2-\sigma`$, which is $`x_{0i}^2-\mu`$ in $`D`$
     dimensions, is a polynomial isomorphism $`Z\to\mathbb C^4`$. The
     differences $`z_i-z_1`$ are linear, the Jacobian is the constant
     $`-2\sqrt{T(T+1)}`$, and the inverse is polynomial.
   - The Gram determinant is linear in $`\sigma`$:
     $`G=\operatorname{Gram}(l,q_2,q_3,q_4)=-\tfrac14T(T+1)\,\sigma`$. The
     reason: $`l_\perp^2=-\sigma`$, and the rest of $`l`$ lies in the span
     of the $`q_i`$. So the Baikov form
     $`G^{\eta-1/2}\prod_iz_i^{\beta_i}\,d^4z`$ is a constant times the
     reduced form of Lemma P.
   - The divisors match: the cones go to $`z_i=0`$ and $`\sigma=0`$ to
     $`G=0`$. Each cusp goes to a point where three $`z_i`$ and $`G`$
     vanish ($`x_2\mapsto(0,0,0,-T)`$). Each edge goes to a line in a plane
     $`\{z_i=z_{i+1}=0\}`$ on which $`G`$ is a constant times a perfect
     square: the quadric is tangent to those planes along the edges.
   - Hence the reduced chains of Lemma P are locally finite twisted chains
     in $`U_B=\{G\prod_iz_i\ne0\}`$ with the Baikov local system. These
     are $`K`$'s reduced keyholes, the regularised corner chains and the
     pieces of $`\tilde R`$ (the corner chains with their tails only for
     the model integrand: item 2, amendment). Lemma P's lift (attach the transverse segment)
     carries their Baikov periods to the periods in $`X'`$, times $`c_\eta`$
     and a constant independent of the weight. So $`\pi_*K`$, the
     position-space chain, is the lift of a Baikov chain (Theorem L). The
     cycle is $`K+F_0`$; $`F_0`$ lies in $`\beta=0`$, where every holomorphic
     form vanishes, and Lemma P's statement does not cover it.
   - At $`\eta=0`$ there is no segment: $`x_0\mapsto(x_\parallel,\nu^2)`$ is
     the double cover of $`Z`$ branched over $`G=0`$, on which $`G^{-1/2}`$
     is single-valued.
   - *Checks.* The identities hold in exact arithmetic (consistency
     checks). The test that could fail compared $`G`$ with the
     repository's own parametrisation
     (`twisted_cycle.chain_point_boundary`) at 90 complex points.
     - Its registered run failed: $`8.6\times10^{-16}`$ against
       $`10^{-30}`$. It passed $`T`$ to that function as a binary float and
       to $`G`$ as an exact rational.
     - Rerun with $`T`$ given as a decimal string: at most
       $`2\times10^{-39}`$ at 40 digits.
2. *The tube as a twisted cycle.* The torus over the geometric cycle is
   not a twisted cycle for $`\eta\ne0`$. The family
   $`T_c(\eta)=(e^{2\pi i\eta}-1)^2\tilde A_c`$ at a near end (at a far end
   $`(e^{4\pi i\eta}-1)(e^{2\pi i\eta}-1)\tilde A_c`$) is one.
   - It is closed, because $`\tilde A_c`$ is (Lemma P).
     - *Amended (run 37; part 13, item 5).* For the full integrand this
       holds only on the compact piece $`S_R\times S_R\times\ell`$: on the
       tails the far propagator $`x_{04}^2`$ vanishes on a real
       2-dimensional set (GATE_6_GLOBAL, "First constraint"). So at a near
       end $`\tilde A_c`$ with its tails is not a twisted chain in $`U_B`$,
       and this item's statements that it is closed and a locally finite
       cycle hold for the model integrand (far propagator frozen) only. The
       far ends were not checked. Part 13's Proposition T\* does not use
       these families.
   - At a near end, by Theorem T (Proposition T′ for the full integrand),
     it is the torus plus $`e^{2\pi i\eta}-1`$ times locally finite chains,
     so it equals the torus at $`\eta=0`$. At a far end (Proposition T″)
     it equals the sum of the two corner tori.
   - For $`\eta\ne0`$ it is a locally finite cycle, compact only at
     $`\eta=0`$.
   - At a near end its period,
     $`P_\eta+(e^{2\pi i\eta}-1)(E^\beta_\eta+E^y_\eta)+(e^{2\pi i\eta}-1)^2G_\eta`$,
     is analytic and equals $`(2\pi i)^3M[F]`$ at $`\eta=0`$ (at a far end
     $`2(2\pi i)^3M[F]`$). This holds for weights in Theorem T's class
     ($`|\operatorname{Re}q|<1-\eta`$ for $`z^q`$); for $`z^{p+1}`$ the chain
     with no circle needs a further regularisation at $`\beta\to1`$.
     Outside that class the limit can fail. For the torsion forms
     $`\sigma_az^{p+1}w`$ of part 7, the locally finite pieces contribute at
     $`\eta=0`$, and a single corner torus is not the limit (part 9).
   - *Check* in Theorem T's model with $`z^{0.2}`$: within $`6.3\,\eta`$ of
     $`P_0`$ at $`\eta=10^{-2},10^{-3},10^{-4}`$ (criterion $`30\,\eta`$).
     An internal review reproduced the four terms from its own closed form
     to $`2\times10^{-15}`$.
3. *The frame at $`\eta=0`$.*
   - *The recorded degeneration is not a test.* The frame of local
     solutions is not a family of cycles holomorphic in $`\eta`$, so its
     normalised determinant, proportional to $`\eta`$, says nothing about
     whether the forms stay a basis.
     - After the change of frame $`B\to B-2\psi(\eta)C`$ and a rescaling of
       the rows by powers of $`\eta`$, it has a limit. Its determinant over
       the row norms is 0.54 at $`\eta=0`$ (closed form). The numerical
       frame is within $`13\,\eta`$ of it (criterion $`100\,\eta`$).
     - Its pure-power row tends to $`-2`$ times the tube's period vector
       (within $`6.1\,\eta`$; internal review).
     - This settles nothing either. The renormalisation is not holomorphic
       at $`\eta=0`$: rows are rescaled by powers of $`\eta`$, and
       $`\psi(\eta)\sim-1/\eta`$. The rows other than the pure power are
       not limits of periods of cycles holomorphic in $`\eta`$: their values
       at $`\eta=0`$ are not proportional to the tube's period vector, as
       the collapse below would require. What matters is whether the forms
       stay a basis.
   - *They do not.* The computation is integration by parts over two
     finite fields, in a window $`n\in[-N,N]^4`$.
     - Its setup: $`s=-1`$; unknowns $`\int z^nG^{\gamma+m}\prod_iz_i^{\beta_i}d^4z`$
       with $`m=-1,0`$ and $`\gamma=\eta-\tfrac12`$. The relations are
       $`\partial_j(z^nG^{\gamma+m}\prod_iz_i^{\beta_i})`$ for $`m=0,1`$ and the
       links $`J(n,0)=\sum_kg_kJ(n+k,-1)`$ that stay in the window. Adding
       the level $`m=-2`$ changes none of the results (internal review).
     - For generic $`\eta`$, and at $`\eta=1/5\ (N=3)`$, the 81 forms with
       $`n\in[-1,1]^4`$ reduce to $`z^{p-1}w`$, $`z^pw`$, $`z^{p+1}w`$, which
       are independent. So do $`z^{p\pm2}w`$, $`(z_1/z_3)z^pw`$ and
       $`Gz^pw`$.
     - At $`\eta=0`$ the relations lose rank 2, at $`N=2`$ and $`N=3`$,
       and at $`N=4`$ (11484 against 11486, a stability check fixed before
       its run). The three forms then satisfy two relations (at $`N=2`$ one
       combination of them; both from $`N=3`$ on). They are the same modulo
       both primes, and exact over $`\mathbb Q`$ at $`N=3`$ (internal review,
       with its own implementation):

       ```math
       z^{q}w\;=\;\frac{M[z^{q}]}{M[z^{p+1}]}\;z^{p+1}w\quad\text{in }H^4\text{ at }\eta=0,\qquad q=p-1,\,p .
       ```

     - The display was computed at three $`(p,t)`$ with $`s=-1`$; given the
       collapse, its coefficients are forced by the tube's periods.
     - At $`p=1/7`$, $`t=-17/10`$ the coefficients are $`-4/3`$ and $`-8`$.
       That the relations annihilate the tube's periods was a prediction
       fixed before the run, and it held exactly.
     - Two further points, $`(p,t)=(2/9,-29/10)`$ and $`(3/11,-6/5)`$, were
       a test fixed before their run: drop 2, two relations, both
       annihilating the tube exactly. It held.
   - *Where the drop comes from.* Opposite edge values and the value at
     infinity add up to $`D/2`$, so four resonant edges force infinity.
     Among the patterns that can occur, the drop is 2 only for the
     $`z^p`$ family: at one point and $`N=3`$, every other pattern gives 0,
     up to the reflections $`1\leftrightarrow3`$ and $`2\leftrightarrow4`$.
     - The patterns computed: only infinity resonant; only edges 12 and
       23; only edges 23 and 34 (internal review); only edge 12; only one
       opposite pair with infinity.
     - The hypothesis fixed before the last two cases, a drop of 1 for
       each opposite pair with infinity, failed. That is recorded.
     - The pattern is that of Proposition S below: the form
       $`\prod_ix_{0i}^{-2\nu_i}d^4x_0`$ is invariant under the stabiliser of
       the square exactly when $`\sum_i\nu_i=4`$, $`\nu_1=\nu_3`$ and
       $`\nu_2=\nu_4`$, and each of the diagnostic patterns breaks one of
       these conditions.
   - *Consequences.*
     - At $`\eta=0`$ every compact twisted cycle pairs with
       $`z^qw`$, for every $`q\in p+\mathbb Z`$, as $`M[z^q]`$ times a
       constant of the cycle (Proposition S, which proves the collapse for
       all $`q\in p+\mathbb Z`$, all $`p\notin\mathbb Z`$ and all $`s,t`$).
       That covers the value at $`\eta=0`$ of any holomorphic family of
       compact cycles. It also covers the limit of the periods of any family
       whose periods against the window forms stay bounded as $`\eta\to0`$.
     - The unit-circle functional is the coefficient of the collapse, not a
       property of the tube alone. The double poles of the Mellin–Barnes
       form, $`M[z^q]`$ times one constant, are consistent with this.
     - At the double pole the identities for $`z^{p\pm1}`$ follow from the
       one for $`z^p`$, because the Lorentzian periods of the window forms
       have at most a double pole at $`\eta=0`$ (part 6, the pole bound).
       The Mellin–Barnes check also verifies the identities directly.
     - Consider any frame of cycles holomorphic in $`\eta`$, with periods
       against the window forms bounded near $`\eta=0`$. Its period matrix
       against these three forms has rank at most 1 at $`\eta=0`$. So no
       frame stays a basis against them.
     - Hence the double-pole coefficients of their periods (the identities
       $`4M[z^q]`$) cannot certify the class identity of condition 2: at
       $`\eta=0`$ two directions of the cycle lattice are invisible to them.
       At each fixed $`\eta\ne0`$ they are a basis, so their full periods
       there do determine the class.
     - At $`\eta=0`$ the window's quotient also grows. Modulo the window's
       relations the 81 forms span 5 dimensions at $`N=3`$, against 3 for
       $`\eta\ne0`$. It is also 5 with level $`-2`$ added and in the window
       $`|n|_1\le8`$.
       - The two extra directions are torsion: they are $`b^TR_1`$ with
         $`b^TR(0)=0`$, so they are exact for every $`\eta\ne0`$.
       - Modulo them the span is 3 (internal review).
       - Whether they survive as classes of $`H^4`$ at $`\eta=0`$: part 7.
         They are $`\sigma_az^{p+1}w`$, the images of two classes of $`H^3`$
         that exist only at $`\eta=0`$.
   - *What a frame that stays a basis would need.*
     - The relations are affine in $`\eta`$. So
       $`u_q=z^qw-(M[z^q]/M[z^{p+1}])\,z^{p+1}w`$, exact at $`\eta=0`$, is
       $`\eta`$ times a fixed combination of window forms, modulo the
       relations, at every $`\eta\ne0`$. The class of $`u_q/\eta`$ therefore
       extends holomorphically to $`\eta=0`$.
     - $`z^{p+1}w`$, $`u_{p-1}/\eta`$ and $`u_p/\eta`$ are still dependent at
       $`\eta=0`$. The combination
       $`(1+p)\,z^{p+1}w+p(1-p)^2\,u_{p-1}/\eta+2p^3\,u_p/\eta`$
       is exact at $`\eta=0`$ modulo the window's relations, so it is
       $`\eta`$ times a holomorphic family.
       - This was found by the internal review at $`N=3`$: at
         $`(p,t)=(1/7,-17/10)`$ and $`(2/9,-29/10)`$, and at $`(3/11,-6/5)`$
         as a prediction fixed before the run.
       - It implies an identity between the double-pole coefficient of
         $`z^{p+1}w`$ and the simple-pole coefficients of the $`u_q`$. For the
         Euclidean Mellin–Barnes periods that identity holds to $`10^{-21}`$
         or better.
     - Divide that combination by $`\eta`$ once more. Together with
       $`u_{p-1}/\eta`$ and $`u_p/\eta`$ it gives three classes that are
       independent at $`\eta=0`$, modulo the window's relations and its two
       torsion directions (at $`p=1/7`$).
       - The power forms have index $`\eta^3`$ in this frame: against any
         frame of cycles holomorphic in $`\eta`$, their period matrix has
         determinant $`O(\eta^3)`$.
       - Simple monomials such as $`(z_1/z_3)z^pw`$ and $`Gz^pw`$ are zero
         modulo the relations and the torsion at $`\eta=0`$, so they give no
         frame.
     - Whether this is a frame of $`H^4`$ at $`\eta=0`$, and dual to the
       cycle lattice, is not checked.
     - With it, the class statement at the double pole involves the
       $`1/\eta`$ and $`\eta^0`$ terms of the power periods. Neither is
       computed.
   - The chain-level route (Lemma P and what follows it) does not depend on
     any of this.
   - *Record.* Four predictions fixed before their runs failed, and are
     kept:
     - the comparison with `chain_point_boundary` (the harness, above);
     - no drop in rank at $`\eta=0`$;
     - the three forms a basis at $`\eta=0`$;
     - a drop of 1 for each opposite pair of edges with infinity.

     All of the internal review's own checks passed. One of its runs was
     repeated after a typing error in its configuration.
4. *Why the forms collapse: the stabiliser of the null square.*

   **Proposition S** ($`D=4`$). Let $`U`$ be the complement of the four
   cones in $`\mathbb C^4`$ and $`w=d^4x_0/\prod_ix_{0i}^2`$. Embed
   $`x\mapsto X(x)=(x,x^2,1)`$, with $`\langle X(x),X(y)\rangle=-(x-y)^2/2`$.
   Let $`V`$ be the span of the four $`X(x_i)`$, let $`e_\pm`$ be the
   isotropic vectors of the plane $`V^\perp`$, and put
   $`w_\pm=\langle X(x_0),e_\pm\rangle`$. Put
   $`u_1=x_{03}^2/x_{01}^2`$, $`u_2=x_{04}^2/x_{02}^2`$, $`u_3=w_+/w_-`$, and
   $`\eta_H=d\log u_1\wedge d\log u_2\wedge d\log u_3`$. Then:

   1. The conformal Killing fields that vanish at the four corners form an
      abelian algebra of dimension 3. It preserves $`z`$ and $`w`$, and
      acts on $`u_1,u_2,u_3`$ by constant characters. Their matrix is
      nonsingular ($`-2i`$ in the basis of `stabiliser_generators`).
   2. On $`U`$,
      $`w=P^{-1}\,d\log z\wedge\eta_H`$ with $`P`$ a constant
      ($`P=\pm16iT`$ for $`s=-1`$, $`t=-T`$; the sign is the labelling of
      $`e_\pm`$).
   3. $`w_+w_-=\tfrac12\langle e_+,e_-\rangle\,(x_{01}^2x_{03}^2/s)\,(1+z)`$.
      So on $`U`$ the set $`\{w_+w_-=0\}`$ is the hypersurface
      $`\{z=-1\}`$. Its two components $`D_\pm=\{w_\pm=0\}`$ are
      exchanged by $`\nu\to-\nu`$.
      - They are the light cones of the two points $`x_*^\pm`$ that are
        null-separated from all four corners, the quadruple-cut points.
        $`e_\pm`$ is proportional to $`X(x_*^\pm)`$, so $`w_\pm`$ is a
        constant times $`(x_0-x_*^\pm)^2`$.
      - So $`u_3`$ is a constant times $`(x_0-x_*^+)^2/(x_0-x_*^-)^2`$.
      - $`D_\pm`$ are smooth in $`U`$: their vertices $`x_*^\pm`$ lie on all
        four cones.
   4. For a weight $`F`$ and a primitive $`\mathcal F`$ with
      $`\mathcal F'(z)=F(z)/z`$,
      $`F(z)\,w=d\big(P^{-1}\mathcal F(z)\,\eta_H\big)`$ on
      $`U\setminus\{z=-1\}`$, on the cover where $`\mathcal F`$ is
      defined.
   5. For $`q\in p+\mathbb Z`$, $`p\notin\mathbb Z`$, the form
      $`z^qw-\big(M[z^q]/M[z^{p+1}]\big)\,z^{p+1}w`$ is zero in the twisted
      de Rham cohomology of $`U`$ with the local system of $`z^p`$. The
      same holds in the Baikov space.

   *Proof.*
   1. Solve the 16 linear conditions on the 15 parameters of a conformal
      Killing field; the solution space has dimension 3. The three fields
      commute, and for each of them
      $`\operatorname{div}V=\sum_iV(\log x_{0i}^2)`$ and $`V(\log z)=0`$.
      All of this is exact (`stabiliser_generators`, at $`T=1/3`$). For
      every $`T`$ it holds symbolically, with $`T=1/(\mu^2-1)`$ and
      $`\sqrt{T(T+1)}=\mu/(\mu^2-1)`$ (internal review). In the embedding
      the stabiliser is $`X_i\to\lambda_iX_i`$ with
      $`\lambda_1\lambda_3=\lambda_2\lambda_4=1`$ (adjacent corners are
      orthogonal), times the rotations of $`V^\perp`$: a 3-dimensional
      torus. For four generic points it would be 1-dimensional.
   2. Each of $`w`$, $`d\log z`$, $`d\log u_a`$ is invariant under the
      three fields, so $`P`$ is a function of $`z`$ alone (Lüroth: the
      invariant rational functions are functions of one generator).
      - Along a rational line on which $`z`$ varies, $`P`$ cancels exactly
        to $`16i/3`$ ($`T=1/3`$).
      - For every $`T`$, with the rows of the Jacobian cleared of
        denominators, the determinant is $`\mp(8T/\mu)\prod_ix_{0i}^2\,w_+w_-`$
        identically in $`\mathbb Q(\mu)[x_0]`$. So $`P=\pm16iT`$ (internal
        review).
      - Numerically, at $`T=1.7`$ and $`5.59`$, it is constant to
        $`10^{-49}`$ at 40 random complex points (`stabiliser_checks`).
   3. Write $`X(x_0)=v+w`$ with $`v\in V`$ and $`w\in V^\perp`$. From
      $`\langle X(x_0),X(x_i)\rangle=-x_{0i}^2/2`$, the coefficients of $`v`$
      are $`x_{03}^2/s`$, $`x_{04}^2/t`$, $`x_{01}^2/s`$, $`x_{02}^2/t`$. The
      null condition $`\langle X,X\rangle=0`$ then gives
      $`\langle w,w\rangle=x_{01}^2x_{03}^2/s+x_{02}^2x_{04}^2/t=(x_{01}^2x_{03}^2/s)(1+z)`$,
      and $`\langle w,w\rangle=2w_+w_-/\langle e_+,e_-\rangle`$. Finally
      $`w_\pm=-\nu\pm\lambda\langle X,M\rangle`$, with $`N=(e_2,0,0)`$
      and $`M`$ spanning $`V^\perp`$, and $`\langle X,M\rangle`$ even in
      $`\nu`$. The light cones: $`x_*^\pm=(0,1/2\mu,\mp i/2\mu,0)`$ with
      $`\mu^2=(T+1)/T`$ are null-separated from the corners, and
      $`w_\pm/(x_0-x_*^\pm)^2`$ is constant (exact for every $`T`$ in the
      internal review; to $`10^{-50}`$ in `stabiliser_checks`).
   4. By 2, since $`d\mathcal F=F\,d\log z`$ and $`d\eta_H=0`$.
   5. For $`F=z^q`$, $`\mathcal F=z^q/q`$ is a section of the same local
      system, so $`z^qw`$ is exact off $`D_\pm`$. Let $`\gamma`$ be a
      compact twisted cycle in general position. Stokes on $`\gamma`$
      minus a tube around $`D_+\cup D_-`$ gives
      $`\int_\gamma z^qw=(2\pi i/P)\sum_\pm\pm\int_{\gamma\cap D_\pm}(z^q/q)\,d\log u_1\wedge d\log u_2`$.
      - The residues of $`d\log u_3`$ are $`\pm1`$, and the crossings of
        $`D_+`$ and $`D_-`$ give no double residue.
      - On $`D_\pm`$ the cross-ratio is $`-1`$, so
        $`z^{p+k}=(-1)^kz^p`$ there, and
        $`\int_\gamma z^{p+k}w=\frac{(-1)^k}{p+k}\,C(\gamma)`$ with
        $`C(\gamma)`$ independent of $`k`$.
      - Since $`M[z^{p+k}]`$ is proportional to $`(-1)^k/(p+k)`$, the form
        of part 5 pairs to zero with every compact twisted cycle.
      - $`\nabla=d+p\,d\log z`$ is regular singular. So
        $`H^4_{\rm dR}(U,\nabla)\cong H^4(U,L)`$ (Deligne's comparison), and
        this is dual over $`\mathbb C`$ to the compact twisted homology
        $`H_4(U,L^\vee)`$. Hence the form is zero in cohomology.
      - Restrict to $`\nu\ne0`$ and take the part odd under
        $`\nu\to-\nu`$ ($`w`$ is odd, $`z`$ even). That is the Baikov
        space at $`\eta=0`$ (part 1). $`\blacksquare`$

   *What it settles.*
   - The collapse found by integration by parts, for every
     $`q\in p+\mathbb Z`$ and all $`p`$, $`s`$, $`t`$.
   - The integration by parts agrees with it in all the cases tested: the
     two relations at three points, and, as a prediction fixed before the
     run, the coefficients for $`k=\pm2`$. Those are $`-68/75`$ and
     $`8000/63869`$ at $`p=1/7`$, $`t=-17/10`$, and they hold modulo both
     primes.
   - Take a weight $`F`$ such that $`F`$ and its primitive $`\mathcal F`$
     are single-valued on $`\gamma`$, for instance when $`\gamma`$ lifts to
     the cover of $`\log z`$, as the tube does. The same computation gives
     $`\int_\gamma F\,w=\big((2\pi i)^3/P\big)\sum_ja_jn_j\,\mathcal F(\zeta_j)`$.
     - Here the $`\zeta_j`$ are points over $`z=-1`$, the $`n_j`$ integers
       (from $`H_2((\mathbb C^*)^2)`$), and the $`a_j`$ the coefficients of
       the twisted chain.
     - So such a cycle sees the weight only through the values of
       $`\mathcal F=\int F\,dz/z`$ over $`z=-1`$.
     - The hypothesis on $`\mathcal F`$ is needed. A small 4-torus around a
       quadruple-cut point does not meet $`z=-1`$. Yet $`\int w`$ over it
       is $`(2\pi i)^4/\det(\partial(x_{0i}^2)/\partial x_0)\ne0`$: that is
       $`F=1`$, $`\mathcal F=\log z`$, and the box's leading singularity
       (internal review, to $`2\times10^{-16}`$).
     - Part 5 is unaffected: $`z^q/q`$ is a twisted section, and that torus
       is not a twisted cycle for $`p\notin\mathbb Z`$.
   - The unit-circle functional is the difference of the two principal
     values,
     $`M[F]=\big(\mathcal F(e^{i\pi})-\mathcal F(e^{-i\pi})\big)/2\pi i`$.
     The tube of Theorem T has period $`(2\pi i)^3M[F]`$. That is of the
     form above with the two principal points and opposite signs: $`\log z`$
     is single-valued on the tube, so the formula applies to it. Its
     arc $`\ell`$ ends at $`x=1`$, where $`\rho=0`$ and the transverse circle
     collapses; only in the corner limit $`\beta,y\to0`$ are its ends at
     $`z=e^{\mp i\pi}`$. That the tube meets $`D_\pm`$ on the two principal
     sheets is inferred from its period, not checked directly.
   - The diagnostic exponents (a) to (e) break the invariance, and there
     the drop disappears.

   *What it does not settle.*
   - Which combination the Lorentzian contour selects. That is the
     principal pair, four times, and it is the content of Theorem G and of
     the chain-level route.
   - Anything at $`\eta\ne0`$. There $`\sum_i\nu_i=4\ne D`$ breaks the
     invariance, and the three forms are independent.
   - The dependence at first order in $`\eta`$ found by the review of
     part 3,
     $`(1+p)\,z^{p+1}w+p(1-p)^2u_{p-1}/\eta+2p^3u_p/\eta\equiv0`$ at
     $`\eta=0`$. Proposition S works at $`\eta=0`$ only; part 5 below
     reduces this dependence to one exact identity.
   - The extra two classes of the window at $`\eta=0`$. They are torsion
     directions of the window's relations, exact for every $`\eta\ne0`$
     (internal review). Whether they come from the same mechanism is open.
   - Whether this exactness identity appears in the literature. That was
     not checked.
     - The closest known material is the $`d\log`$ form of the
       four-dimensional box integrand (Arkani-Hamed, Bourjaily, Cachazo and
       Trnka), whose arguments involve $`(x_0-x_*)^2`$ at the
       quadruple-cut points (Britto, Cachazo and Feng).
     - Also close: the dual conformal invariance of the box (Drummond,
       Henn, Smirnov and Sokatchev).
     - These were recalled from memory by the internal review, not
       re-read.

   *Checks* (criteria fixed before each run).
   - Exact: the generators, and the constancy of $`P`$ along a rational
     line.
   - Numerical: $`P`$ constant to $`10^{-49}`$ and $`|z+1|\le2\times10^{-49}`$
     on $`D_\pm`$, at three values of $`T`$.
   - The first run of the last check failed: $`|z+1|=2/3`$, because its
     criterion used $`z`$ without the factor $`x_{13}^2/x_{24}^2=3`$. The
     rerun with the cross-ratio passed. The failure is recorded.
   - Reviewed internally (review 10), with corrections. The review's
     corrections: the hypothesis on $`\mathcal F`$ in the statement for
     general weights, which was false without it; the proof for every
     $`T`$; and the light cones.
   - Its own checks:
     - the algebra exact for every $`T`$;
     - the coefficients of part 5 for $`k=-2,-1,0,2`$ at a second point
       with $`s\ne-1`$, by its own integration by parts;
     - the counterexample above.

     For $`k=\pm3`$ the window was too small to decide; that is recorded
     as inconclusive.
5. *The first order in $`\eta`$.*

   **Proposition S′.** Let $`q\in p+\mathbb Z`$,
   $`c_q=M[z^q]/M[z^{p+1}]`$, $`u_q=z^qw-c_q\,z^{p+1}w`$,
   $`f_q=z^q/q-c_q\,z^{p+1}/(p+1)`$, and $`\Psi_q=P^{-1}f_q(z)\,\eta_H`$.

   1. $`f_q`$ vanishes on $`z=-1`$, on every sheet, and $`(1+z)\,d\log u_3`$
      is regular on $`U`$. So $`\Psi_q`$ is regular on $`U`$.
      - On $`U\cap\{G\ne0\}`$, the double cover of the Baikov space,
        $`\nabla_\eta\Psi_q=u_q+\eta\,d\log G\wedge\Psi_q`$.
      - $`\Psi_q`$ is odd under $`\nu\to-\nu`$, so this holds on the Baikov
        space, for every $`\eta`$.
      - Hence $`u_q=\eta\,v_q`$ in $`H^4`$ for every $`\eta\ne0`$, with

      ```math
      v_q=-d\log G\wedge\Psi_q=K(z)\,\varphi_q(z)\,w,\qquad
      \varphi_q=\frac{f_q}{1+z},\qquad
      K=\frac{z_2+z_4}t-\frac{z(z_1+z_3)}s.
      ```

      An earlier display, $`\frac st\big(\frac{z_2z_4(z_1+z_3)}{z_1z_3}-z_2-z_4\big)`$,
      is $`-s`$ times this. The two agree at $`s=-1`$, where every window run
      is done; the identity $`(1+z)Z(\log G)=-K`$ needs this form for general
      $`s`$ (internal review 18).

      So the holomorphic extension of $`u_q/\eta`$ is an explicit form, not
      only a class found in the window.
   2. The identity behind it. Let $`Z`$ be the vector field dual to
      $`d\log z`$ in the frame $`(d\log z,d\log u_1,d\log u_2,d\log u_3)`$.
      Then $`(1+z)\,Z(\log G)=-K`$.
      - In Baikov variables $`Z`$ is fixed by $`Z(\log z)=1`$,
        $`Z(\log z_3/z_1)=Z(\log z_4/z_2)=0`$ and $`Z(\log G/m^2)=0`$.
      - Here $`m=\langle X(x_0),M\rangle`$, which turns out to be linear in
        $`z`$.
      - Equivalently $`(1+z)\,Z(\log x_{01}^2x_{03}^2)=-(K+z)`$, since
        $`G/(w_+w_-)`$ depends on $`u_3`$ alone (internal review).
   3. Modulo the torsion (classes exact for every $`\eta\ne0`$), the
      first-order relation of the review of part 3 is equivalent to one
      statement: $`(K+z)\,\tilde g\,w`$ is exact at $`\eta=0`$, where
      $`\tilde g=z^{p-1}\big((1+p)z-(1-p)\big)`$.
      - Integration by parts certifies the stronger form, modulo the
        window's relations themselves.
      - The two forms of the relation, with $`v_q`$ and with the window's
        representatives, differ by torsion. $`v_q`$ and the window's
        representative of $`u_q/\eta`$ differ by a class that is not zero
        modulo the window's relations (internal review).

   *Proof.*
   1. By Proposition S part 2, $`\nabla_0\Psi_q=u_q`$. The twist $`G^\eta`$
      adds $`\eta\,d\log G\wedge\Psi_q`$. Finally
      $`d\log G\wedge\eta_H=Z(\log G)\,d\log z\wedge\eta_H=P\,Z(\log G)\,w`$,
      and part 2 gives $`Z(\log G)`$.
   2. $`Z`$ is determined by the four conditions. Since $`G`$ and $`m`$ are
      explicit, $`(1+z)Z(\log G)+K`$ is a rational function.
      - It is identically zero at $`T=1/3`$ and $`T=1/8`$ (exact;
        `frame_log_G`).
      - It is identically zero for every $`T`$, with $`T=1/(\mu^2-1)`$ and
        $`\mu`$ a symbol (`frame_log_G("mu")`). An internal review found the
        same independently: in $`\mathbb Q(\mu)[x_0]`$, with $`Z`$ computed
        in position space by Cramer's rule. There $`Z(\log G/m^2)=0`$ also
        holds identically.
   3. With $`h=z^{p-1}(1+z)^2`$ one has
      $`p(1-p)^2f_{p-1}+2p^3f_p=p\,z\,h'(z)=p(1+z)\tilde g`$. So
      $`p(1-p)^2v_{p-1}+2p^3v_p=pK\tilde gw`$. By the collapse,
      $`z\tilde gw\equiv\frac{1+p}p\,z^{p+1}w`$ at $`\eta=0`$. The relation
      $`(1+p)z^{p+1}w+pK\tilde gw\equiv0`$ is therefore
      $`p(K+z)\tilde gw\equiv0`$. $`\blacksquare`$

   *What it settles.*
   - The holomorphic extension of $`u_q/\eta`$ is global and explicit.
   - The coefficients $`1+p`$, $`p(1-p)^2`$ and $`2p^3`$ of the review's
     relation are those for which the combination of the $`f_q`$ is
     $`p\,z\,h'(z)`$. Here $`h=z^{p-1}(1+z)^2`$ vanishes to second order at
     $`z=-1`$, while the $`f_q`$ of Proposition S vanish only to first order.
     Why that combination vanishes at first order is the open statement
     below.
   - The relation itself is reduced to the exactness of $`(K+z)\tilde gw`$
     at $`\eta=0`$.

   *What it does not settle.* Why $`(K+z)\tilde gw`$ is exact at $`\eta=0`$.
   Part 12 explains it up to one coefficient: every corner torus
   annihilates it, and what remains is its coordinate on the one window
   class that no torus sees.
   - Integration by parts certifies it in the window, modulo the window's
     relations themselves and not only modulo its torsion.
   - It is exact on position space too, not only on the Baikov space. It
     reduces to zero with the relations from vector fields tangent to
     $`G=0`$ alone: 31 polynomial fields of degree at most 2, times
     monomials, at $`N=3`$ (internal review). So a primitive regular at
     $`\nu=0`$ exists.
   - No primitive of the equivariant kind was found. Three searches failed,
     all recorded:
     - $`\sum_aV_a(B_a)\tilde gw`$ plus an invariant remainder, with the
       three stabiliser generators and $`B_a`$ Laurent monomials up to
       exponent 3 (exact up to exponent 2, modulo a prime up to 3);
     - the same with the primitives $`P^{-1}F\eta_H`$ along $`Z`$ added, for
       $`F`$ divisible by $`1+z`$ (internal review, up to exponent 2);
     - the same with the odd forms
       $`P^{-1}z^p(1+z)\tilde h\,d\log G\wedge d\log u_a\wedge d\log u_3`$
       added (internal review, up to exponent 2).
   - So the obstacle is the Laurent ansatz in the frame. The certified
     primitive's frame coefficients presumably have denominators such as
     $`w_\pm`$, $`1+z`$ or $`\nu`$.

   *Checks* (criteria fixed before each run).
   - The identity of part 2, exact at $`T=1/3`$ and $`T=1/8`$ (the
     registered check), and for symbolic $`T`$ (added after the review).
   - In the window ($`N=3`$, $`p=1/7`$, $`s=-1`$, $`t=-1/3`$; both primes):
     - $`u_q-\eta v_q`$ reduces to zero at random $`\eta`$ and at
       $`\eta=1/5`$, for $`q=p-1,p`$;
     - $`(K+z)\tilde gw`$ reduces to zero at $`\eta=0`$;
     - $`z^{p+1}w`$ does not (control).
     - The same at $`t=-17/10`$, a further prediction fixed before its
       run.
   - The torsion of the window is again 2-dimensional (rank of the jet
     matrix).
   - Reviewed internally (review 11), with corrections:
     - the place where the identity of part 1 holds;
     - part 2 for every $`T`$;
     - the equivalence of part 3 holds modulo torsion;
     - the interpretation of the coefficients;
     - the scope of the failed search.

     The review confirmed part 1, the frame identity, the algebra and the
     window results with its own code; none of its checks failed.
6. *The pole bound on the window forms.*

   **Lemma (pole bound).** Let $`p\notin\mathbb Z`$. For every window form
   $`z^nG^{\gamma+m}\prod_iz_i^{\beta_i}d^4z`$ ($`n\in\mathbb Z^4`$, $`m\in\mathbb Z`$),
   the Lorentzian period has a pole of order at most 2 at $`\eta=0`$.
   - More precisely, write $`d=-n`$ for the shift of the box's indices
     (part 2 of the proof), and $`D_d=\sum_id_i`$. The order is at most
     $`\max(o_p,o_{\rm int})-[\,2m\le D_d\,]`$.
   - Here $`o_p`$ is the largest $`a+b-1`$ over the pinches of $`p`$-type
     below, and $`o_{\rm int}=1`$ if $`2+D_d-m\le0`$, else 0
     (`window_pole_order`).

   *Proof.*
   1. *The two classes coincide.*
      - For $`\eta\ne0`$, the Mellin–Barnes functions times Baikov's constant
        satisfy the integration-by-parts and dimension-shift relations. So
        they are the periods of a class, the Euclidean class. (No real
        Euclidean domain exists for light-like legs; the class is defined by
        its periods.)
      - By the box identity (CUSP_LOCAL_MODEL section 13, consequence 2:
        $`|\operatorname{Re}p|<1-\eta`$, $`0<\eta<\tfrac12`$, spacelike
        diagonals, all $`T>0`$), continued in $`q`$, it has the Lorentzian
        periods on $`z^{p-1}w`$, $`z^pw`$ and $`z^{p+1}w`$.
      - The continuation is legitimate. The regularised cycle depends on
        $`q`$ only modulo 1, and the identity's constant is independent of
        $`q`$.
      - These three forms are a basis for $`\eta\ne0`$, so the two classes
        are equal, and they have the same period on every window form.
      - So the lemma bounds the class with the continued Lorentzian
        periods. That the actual Lorentzian chain has this class is the
        chain-level route.
   2. *Each window form is a box.* The window form has $`z_i`$-exponents
      $`n_i-\nu_{0,i}`$, with $`\nu_0=(1+p,1-p,1+p,1-p)`$. By Baikov's formula
      its Euclidean period is a constant times the box with indices
      $`\nu_0+d=(1+p+d_1,1-p+d_2,1+p+d_3,1-p+d_4)`$, $`d=-n`$, in $`D+2m`$
      dimensions.
      - The constant is
        $`\pi^{(D'-3)/2}\Gamma((D'-3)/2)^{-1}G(q)^{(4-D')/2}/8`$, with
        $`D'=D+2m`$. It is finite and nonzero at $`\eta=0`$ for every $`m`$
        (internal review, which also checked the dimension-shift link with
        it to $`10^{-42}`$).
      - An earlier version attached $`\nu_0+n`$. The internal review
        corrected the sign. The bound and the counts over symmetric windows
        do not depend on it.
      - In the window's normalisation the $`z_i`$ are the Lorentzian
        $`x_{0i}^2`$, the negatives of the Euclidean squared distances. So
        the window form's period is a constant depending only on the level
        $`m`$, times $`(-1)^{|n|}`$, times the box, with
        $`|n|=n_1+n_2+n_3+n_4`$. The pole
        orders do not see the sign; ratios between forms do (part 10, run
        20).
   3. *Its poles come from pinches.* In the one-fold Mellin–Barnes form with
      these indices, the poles at $`\eta=0`$ come only from pinches between
      left and right poles. A left pole of order $`a`$ meeting a right pole of
      order $`b`$ gives $`\eta^{-(a+b-1)}`$.
      - *The $`p`$-type poles.* On the left, $`\Gamma(\nu_2+w)`$ and
        $`\Gamma(\nu_4+w)`$ have poles at $`w=p-1-j`$, for $`j\ge d_2`$ and
        $`j\ge d_4`$ respectively. On the right, $`\Gamma(\nu_1-\lambda-w)`$
        and $`\Gamma(\nu_3-\lambda-w)`$ have poles at $`w=p-1+J+\eta`$, for
        $`J\ge d_1-D_d+m`$ and $`J\ge d_3-D_d+m`$.
      - *The integer-type poles* ($`\Gamma(\lambda+w)`$ against $`\Gamma(-w)`$)
        pinch, simply, exactly when $`2+D_d-m\le0`$.
      - *The prefactor* $`1/\Gamma(2\eta+2m-D_d)`$ has a simple zero exactly
        when $`2m\le D_d`$.
      - For $`p\notin\mathbb Z`$, $`p`$-type and integer-type poles never
        coincide, and separate pinches do not add.
   4. *The worst case is 2.* A double–double pinch needs
      $`\min(d_1,d_3)+\min(d_2,d_4)\ge m`$. That forces $`D_d\ge2m`$, so the
      prefactor vanishes and the order is $`3-1=2`$. Every other pinch has
      $`a+b-1\le2`$. $`\blacksquare`$

   *What it settles.* The bound used in part 3. So at the double pole the
   identities $`4M[z^q]`$ for $`q=p\pm1`$ do follow from the one for
   $`q=p`$. It also bounds the window periods of the Lorentzian class, as the
   rank statement there requires.

   *Checks* (criteria fixed before the run).
   - Over the window $`[-3,3]^4`$ the predicted orders agree with the internal
     review's independent pinch count: 1195 and 1206 forms of orders 1 and 2
     at level $`-1`$, and 1365 and 1036 at level 0, none of order 3 or more.
     - This is a consistency check.
     - With the corrected sign they also agree form by form, on all 257 049
       pairs $`(n,m)`$ in $`[-6,6]^4\times[-4,4]`$ (internal review).
     - The maximum there is 2.
   - The test that could fail: direct numerical evaluation of the
     Mellin–Barnes box for six forms, covering the four mechanisms and both
     levels.
     - The forms are given by their index shifts $`d`$: $`0`$, $`(0,0,0,-1)`$,
       $`(-1,-1,-1,-1)`$ and $`(3,-3,-3,3)`$ at $`m=0`$; $`0`$ and
       $`(-2,-2,-2,-2)`$ at $`m=-1`$.
     - The slope of $`\log|I|`$ between $`\eta=10^{-4}`$ and $`10^{-5}`$ is
       within about $`10^{-4}`$ of the predicted order for each (criterion
       $`0.01`$).
   - Reviewed internally (review 12), with corrections: the sign of the
     index shift, and the source of step 1.
     - The review's own evaluator agrees with `mb_box_general` to
       $`10^{-30}`$.
     - It confirmed the six slopes, and four more forms (orders 0 and 2 at
       $`m=1`$, order 2 at $`m=-2`$, order 1), all within the criterion.
7. *The torsion at $`\eta=0`$, and whether the cohomology jumps.*

   **Proposition J.** Let $`V_1,V_2`$ be the two scaling generators of the
   stabiliser (characters $`(-2,0,0)`$ and $`(0,-1,0)`$ on $`(u_1,u_2,u_3)`$ in
   the basis of `stabiliser_generators`). Let $`\sigma_1=(z_1-z_3)/s`$ and
   $`\sigma_2=(z_2-z_4)/t`$ be their conformal factors: the affine functions
   on $`E`$ with the corner values. Put $`\xi_a=\iota_{V_a}(z^{p+1}w)`$ and
   $`\tau_a=\sigma_a\,z^{p+1}w`$ (`torsion_forms`).

   1. On the Baikov space, $`\nabla_\eta\xi_a=2\eta c_a\tau_a`$ for every
      $`\eta`$, with $`c_1=-1`$, $`c_2=-\tfrac12`$ in that basis. So $`\tau_a`$
      is exact for every $`\eta\ne0`$, and $`\xi_a`$ is closed at $`\eta=0`$.
      - With the generators rescaled to characters $`(2,0,0)`$ and $`(0,2,0)`$,
        $`\sigma_a`$ are exactly their conformal factors and $`c_a=1`$
        (internal review).
   2. At $`\eta=0`$, $`\xi_1`$ and $`\xi_2`$ are independent and not exact:
      $`H^3`$ of the twisted de Rham complex has dimension at least 2.
      - There are 3-cycles $`C_2`$ and $`C_1`$, each $`\cong S^2\times S^1`$.
        $`\int_{C_2}\xi_1`$ and $`\int_{C_1}\xi_2`$ are nonzero constants times
        $`\sin\pi(p+1)/(p+1)`$, and $`\int_{C_1}\xi_1=\int_{C_2}\xi_2=0`$
        (`h3_cycle_periods`).
      - The $`S^2`$ is the unit-circle arc of $`z`$, from $`e^{-i\pi}`$ to
        $`e^{i\pi}`$, times the circle of the rotation of $`V^\perp`$. That
        circle collapses at the arc's ends, where $`w_+=w_-=0`$.
      - The $`S^1`$ is the orbit circle of $`V_2`$ (for $`C_2`$) or of
        $`V_1`$ (for $`C_1`$).
   3. The window's two torsion directions are $`\tau_1`$ and $`\tau_2`$. They
      are the images of $`\xi_1,\xi_2`$ under the connecting map of the
      family: $`\tau_a=(\nabla_\eta\xi_a)/2\eta`$.

   *Proof.*
   1. For a scaling generator, $`V(\nu)=\nu\,\sigma_V`$, with $`\sigma_V`$ its
      conformal factor ($`-\sigma_1`$ and $`-\sigma_2/2`$ for the two
      generators of the stated basis). Its component along
      $`n`$ is $`\nu(\lambda+2b_\parallel\cdot x_\parallel)`$, because it
      commutes with $`\nu\to-\nu`$ (an internal review checked
      $`V_a(\nu)=\sigma_a\nu`$ for every $`T`$). $`z^{p+1}w`$ is invariant
      (Proposition S), so with the twist $`\nu^{2\eta}z^p`$ Cartan's formula
      gives $`\nabla_\eta\iota_{V}(z^{p+1}w)=L^\nabla_V(z^{p+1}w)=2\eta\,V(\log\nu)\,z^{p+1}w`$.
   2. By Proposition S,
      $`\iota_{V}w=-P^{-1}d\log z\wedge\iota_V\eta_H`$. For $`V_1`$ this is
      $`-(\chi_1/P)\,d\log z\wedge d\log u_2\wedge d\log u_3`$, with
      $`\chi_1=-2`$.
      - In the embedding, $`C_2`$ is
        $`X=c_1X_1+c_3X_3+c_2e^{i\psi_2}X_2+c_4e^{-i\psi_2}X_4+\alpha e^{-i\psi_3}e_++\beta e^{i\psi_3}e_-`$,
        with $`z=e^{i\varphi}`$, $`\varphi\in[-\pi,\pi]`$, and $`|u_3|=1`$.
      - $`\alpha\beta\propto1+z`$ vanishes at $`\varphi=\pm\pi`$, where the
        $`\psi_3`$-circle collapses.
      - The period factorises as
        $`(4i\chi_1/P)(2\pi)^2\int_{-\pi}^{\pi}e^{i(p+1)\varphi}d\varphi`$.
      - *It avoids infinity and the cones.* Take $`u_1=100`$, $`u_2=2`$ for
        $`C_2`$ (and $`u_2=100`$, $`u_1=9`$ for $`C_1`$). Then
        $`|X_b|\ge\sqrt{u_1}+1/\sqrt{u_1}-\sqrt{s/t}\,(\sqrt{u_2}+1/\sqrt{u_2})-\max|\alpha e_{+,b}+\beta e_{-,b}|>0`$
        on the cycle (0.769 for $`C_2`$, 8.50 for $`C_1`$). Here $`X_b`$ is the
        component that vanishes at infinity. The cones are avoided too,
        since $`x_{0i}^2\propto c_j/X_b`$ with $`c_j\ne0`$.
      - An earlier version used $`u_1=9`$, and its grid check reported that
        the cycle avoids infinity. An internal review found that it does not:
        $`X_b=0`$ at one point. The periods were right because $`\xi_a`$
        extends to the conformal compactification. The check had missed the
        crossing, and that is recorded.
      - *Parity and the descent.* $`C_2`$ is odd under $`\nu\to-\nu`$, which
        acts by $`\psi_3\to-\psi_3-\pi`$. It meets $`G=0`$ along
        $`\{\psi_3=\pm\pi/2\}\times S^1`$ and at its poles.
        - That map fixes $`\{\nu=0\}`$ and acts on its normal bundle by
          $`-1`$. So an odd cycle has zero intersection class with it, and is
          homologous to an odd cycle avoiding it.
        - That cycle descends to a compact twisted cycle of the Baikov space,
          with the same period (internal review).
      - $`C_1`$ is the same with the roles of $`(c_1,c_3)`$ and $`(c_2,c_4)`$
        exchanged.
   3. Integration by parts in the window (run 13, below). $`\blacksquare`$

   *Does the cohomology jump?*
   - *In degree 3.* At $`\eta=0`$, $`H^3\ne0`$: part 2 shows it.
     - For $`2\eta\notin\mathbb Z`$ the twisted cohomology is concentrated
       in degree 4 (part 11, Proposition K). So $`H^3`$ jumps at $`\eta=0`$.
   - *In degree 4.* The window's two extra classes at $`\eta=0`$ are genuine
     if $`\tau_a`$ is not exact at $`\eta=0`$, that is, if $`\xi_a`$ has no
     closed extension to first order in $`\eta`$.
     - Concentration in degree 4 for $`\eta\ne0`$, together with $`H^2=0`$
       at $`\eta=0`$, makes the connecting map an isomorphism from $`H^3`$ at
       $`\eta=0`$ onto the $`\eta`$-torsion of $`H^4`$ of the family (the
       universal coefficient sequences).
     - If moreover that torsion is of order $`\eta`$, the $`\tau_a`$ are not
       exact at $`\eta=0`$, and $`H^4`$ has dimension at least 5 there,
       against 3 otherwise.
     - That is consistent with every window ($`N=2,3,4`$, other window
       shapes, an extra level, exact over $`\mathbb Q`$). The window's 5 is an
       upper bound.
     - None of these three conditions is proved in this part.
       - Part 9 makes two of them unnecessary.
       - Part 11 proves the first for $`2\eta\notin\mathbb Z`$, and part 14
         for $`\eta\in\tfrac12+\mathbb Z`$ when $`p\notin\mathbb Z`$. It fails at
         integer $`\eta\ne0`$, because multiplication by $`G`$ identifies
         the cohomology at $`\eta`$ and $`\eta+1`$.
       - Generic vanishing would not have been enough. The family
         $`(p,\eta)`$ is a special locus, and the resonance at $`\eta=0`$ is
         exactly such a special point. Part 11 uses the non-resonance at
         infinity instead.
     - Part 9 proves directly, from compact cycles at $`\eta=0`$, that
       $`\tau_a`$ is not exact there. The jump then needs only that the
       dimension is 3 for $`\eta\ne0`$.
     - Part 11 proves that, for $`2\eta\notin\mathbb Z`$ and every $`p`$
       (Proposition K). So $`H^4`$ jumps at $`\eta=0`$. The other two
       conditions are not needed for that. $`H^2=0`$ at $`\eta=0`$ would
       give dimension at least 5 there. No upper bound is proved here;
       part 15 gives at most 20, and part 16 exactly 5 at three points; the value does not depend on $`t/s`$ (part 18).
   - *The diagnostic runs.* With the perturbed exponents of the diagnostic
     runs the forms are not invariant under the stabiliser. The
     construction of $`\xi_a`$ fails there, and the drop in rank is 0. This
     is consistent with part 2, but it does not prove that no other
     mechanism exists.

   *Checks* (criteria fixed before each run).
   - Run 13 (window $`N=3`$, $`t=-17/10`$):
     - $`\tau_1`$ and $`\tau_2`$ reduce to zero at random $`\eta`$;
     - at $`\eta=0`$ they do not reduce, but lie in the window's torsion;
     - they are independent modulo the relations, so they span the torsion.
   - Run 14 ($`T=1/3`$):
     - the period of $`\xi_1`$ over $`C_2`$ equals the prediction to 15
       digits at $`p=1/7`$ and $`p=0.13+0.07i`$;
     - the $`\psi`$-sums are constant in $`\varphi`$, at $`-6\pi^2`$, as the
       frame identity requires;
     - the other two generators give $`10^{-18}`$.
     - the same for $`\xi_2`$ over $`C_1`$ (a prediction fixed before its
       run): 15 digits, $`\psi`$-sums constant at $`3\pi^2`$, the others
       $`10^{-20}`$. So the matrix of periods of $`(\xi_1,\xi_2)`$ on
       $`(C_2,C_1)`$ is diagonal and nonsingular.
     - Run 14 used $`u_1=9`$, for which the cycle passes through infinity
       (above). Rerun on the corrected cycles ($`u_1=100`$ for $`C_2`$,
       $`u_2=100`$ for $`C_1`$; `h3_cycle_periods`): the periods agree with
       the prediction to $`10^{-9}`$, and $`|X_b|`$ stays above its lower bound
       on a fine grid.
   - Reviewed internally (review 13), with corrections:
     - the cycles of the first version passed through infinity, now fixed
       with an explicit lower bound;
     - they meet $`G=0`$ along a 2-torus, and the descent now goes by
       parity;
     - the normalisation constants $`c_a`$;
     - the place of the simple-torsion hypothesis, and "first order" in the
       extension.

     The review reproduced the periods to 12 digits with its own frame and
     generators, the Cartan identity exactly for every $`T`$, and the
     torsion span with its own window. Two of its own tolerance checks
     failed on double-precision rounding, and its 30-digit rechecks passed.
8. *A frame that stays a basis, and the class identity in the hidden directions.*
   - *The frame.* Take $`v_{p-1}`$ and $`v_p`$ (Proposition S′) and
     $`F_3=Y/\eta`$, with $`Y=(1+p)\,z^{p+1}w+pK\tilde gw`$.
     - $`Y`$ is exact at $`\eta=0`$ (part 5), so $`F_3`$ is a holomorphic
       family.
     - The three are independent at $`\eta=0`$ modulo the window's
       relations and its two torsion directions (internal review, at
       $`p=1/7`$; the power forms have index $`\eta^3`$ in this frame).
     - The torsion classes pair to zero with the value at $`\eta=0`$ of
       every closed family of cycles whose periods are continuous there,
       since they are exact for $`\eta\ne0`$. A single corner torus is not
       such a value (part 9).
     - So modulo the torsion this frame is dual to the cycle lattice,
       provided that $`H^4`$ at $`\eta=0`$ is that dual plus the torsion (the
       conditions of part 7), and that the frame stays independent there.
       The window shows independence only modulo its own relations; more
       relations could add dependences.
     - Part 13 proves the duality under the tube hypothesis (T), with the
       hard-region cycle as the third direction, and, where
       $`\dim H^4(0)=5`$, without it (Proposition T\*).
   - *What the class identity requires in this frame.* Condition 2 as a
     class identity means
     $`[\Sigma]=\sum_c T_c(\eta)/(e^{2\pi i\eta}-1)^2+(\text{far ends})+R`$
     with $`R`$ in $`\eta^{-1}`$ times the cycle lattice.
     - Here $`\eta^2`$ times the weighted sum over both edge pieces,
       $`\eta^2\big(\sum_{\text{near}}T_c(\eta)/(e^{2\pi i\eta}-1)^2+\sum_{\text{far}}T_c(\eta)/((e^{4\pi i\eta}-1)(e^{2\pi i\eta}-1))\big)`$,
       is a holomorphic family whose periods on the window forms are
       holomorphic at $`\eta=0`$. $`R`$ is $`\eta^{-1}`$ times families with
       bounded window periods.
     - Given the class identity, this follows from it: $`\eta^2[\Sigma]`$ has
       holomorphic window periods (part 6), and $`\eta^2R=O(\eta)`$
       (internal review).
     - The individual corner terms are not closed families with continuous
       periods: each torus pairs nonzero with the torsion (part 9). The sum
       pairs to zero with it, since $`\sigma_a`$ changes sign under
       $`i\to i+2`$.
     - The argument also uses the pole bound (part 6) and $`u_q=\eta v_q`$
       (Proposition S′).

     In particular:
     - Each frame form has the same double pole on $`[\Sigma]`$ as on the
       tubes.
     - For $`v_q`$, the double pole of the Lorentzian period is the
       simple-pole coefficient of the period of $`u_q`$, because
       $`u_q=\eta v_q`$. That is $`b_q-c_qb_{p+1}`$, with $`a_q,b_q`$ the $`\eta^{-2}`$,
       $`\eta^{-1}`$ coefficients of the period of $`z^qw`$.
     - The tubes give $`\sum_c\int_{T_c(0)}v_q/(2\pi i)^2`$, a direct
       integral of an explicit form over the compact tori.
     - Normalised by the double pole of $`z^{p+1}w`$, the condition reads
       $`R_\Sigma(q)=R_T(q)`$:

       ```math
       R_\Sigma(q)=\frac{b_q-c_qb_{p+1}}{a_{p+1}},\qquad
       R_T(q)=\frac{A(v_q)}{A(z^{p+1}w)},\qquad A(F)=N(F)+\tfrac12\big(F_1(F)+F_2(F)\big).
       ```

     - Here $`N`$ is the near-end torus at $`x_2`$, and $`F_1,F_2`$ are the far
       corner tori at $`x_3`$, with the far ends' factor
       $`(e^{4\pi i\eta}-1)(e^{2\pi i\eta}-1)`$. The second edge piece is
       congruent by a proper orthochronous isometry, which preserves $`w`$,
       the chain orientations and the $`-i0`$ prescription. $`K`$ and $`z`$ are
       invariant under $`i\to i+2`$ (checked by the internal review).
   - *The result.* $`R_T(q)=R_\Sigma(q)`$ to a few $`10^{-9}`$, for $`q=p-1`$
     and $`q=p`$, at two points. This was a prediction fixed before the runs.
     - At $`p=0.3`$ on the square at angle 1.1: $`-5.5782312925`$ against
       $`-5.5782312808`$, and $`-8.8888888889`$ against $`-8.8888888800`$.
     - At $`p=0.13+0.07i`$ on another square ($`t/s=1.15`$): relative
       differences $`3\times10^{-9}`$ and $`1.5\times10^{-9}`$.
     - The ends differ for $`v_q`$: at the first point $`N(v_{p-1})=0.7007`$
       against $`F_1=F_2=1.5093`$. Only the weighted sum matches the
       Mellin–Barnes coefficient. For functions of $`z`$ alone the three
       ends are equal.
   - *How much it tests.* The two ratios are not independent. The
     first-order relation $`(1+p)z^{p+1}w+p(1-p)^2v_{p-1}+2p^3v_p\equiv0`$ at
     $`\eta=0`$ holds on both sides.
     - On the Mellin–Barnes side,
       $`(1+p)+p(1-p)^2R_\Sigma(p-1)+2p^3R_\Sigma(p)=0`$.
     - On the tube side the same holds automatically, since the combination
       is exact at $`\eta=0`$.
     - So the two ratios carry one condition beyond the scalar identity
       $`4M[F]`$: one of the two directions the power forms cannot see.
     - *Both sides are universal* (internal review).
       - The Mellin–Barnes side, from the single pinch: with
         $`\Psi_q=\psi(1+q)+\psi(1-q)`$,
         $`R_\Sigma(q)=-\tfrac{c_q}2(\Psi_q-\Psi_{p+1})`$. So
         $`R_\Sigma(p)=-(1+2p)/(2p^2)`$ and
         $`R_\Sigma(p-1)=(2p^2-1)/(p(1-p)^2)`$, independent of $`s,t`$.
       - The tube side: the near torus gives $`-(1+p)/p^2`$, the
         $`\psi(1-q)`$ part, and each far torus $`-1/p`$, the $`\psi(1+q)`$
         part.
       - These are the two end terms of CUSP_LOCAL_MODEL section 11:
         $`\epsilon^2st\,I_\eta[z^p]=2(s/t)^\eta/(\Gamma(1+p)\Gamma(1+\eta-p))+2/(\Gamma(1-p)\Gamma(1+\eta+p))+O(\eta^2)`$.
         The near end carries $`\psi(1-p)`$, the far end $`\psi(1+p)`$.
     - So the check shows that the corner tori, carrying the non-invariant
       form $`v_q`$, reproduce the end-term structure of the single pole
       established there. It re-expresses that result at the level of
       classes and tests the near : far weighting. Other weightings fail by
       large margins: near only, far only, and equal thirds. It is not
       independent evidence beyond section 11's end terms, unless those were
       not already identified with the corner chains' first-order periods.
   - *What it settles.*
     - The class identity of condition 2 imposes a necessary condition at
       the double pole in one direction the power forms cannot see at
       $`\eta=0`$. That condition is satisfied numerically at two points, to
       a few $`10^{-9}`$, and in closed form on both sides.
     - It tests the decomposition into corner chains and a remainder with at
       most a simple pole, including its bookkeeping of near and far ends.
       The Lorentzian side enters through the box identity.
   - *What it does not settle.*
     - The other hidden direction, $`F_3`$. In the power basis its double
       pole involves the $`\eta^0`$ terms of the power periods. Part 10
       shows that it adds no condition at the double pole.
     - That the frame stays a basis in the full cohomology. Part 9 shows it
       for two of the three directions.
     - A proof. This is a check of a necessary condition, at two points.
   - *Checks* (criteria fixed before each run; `hidden_direction_check`).
     - Consistency: the tube ratios $`A(z^q)/A(z^{p+1})`$ equal
       $`c_q=M[z^q]/M[z^{p+1}]`$ to $`10^{-8}`$, and the Mellin–Barnes ratios
       $`a_q/a_{p+1}`$ to $`10^{-15}`$.
     - The test: $`R_T`$ against $`R_\Sigma`$ within $`10^{-3}`$ (measured a
       few $`10^{-9}`$), on two resolutions.
     - Reviewed internally (review 14), with corrections:
       - "holds" replaced by a necessary condition satisfied numerically;
       - the closed forms and their relation to CUSP_LOCAL_MODEL section 11;
       - the hypotheses on the tube families and on the remainder;
       - the conditional duality of the frame.

       The review reproduced the Mellin–Barnes side (closed forms, to
       $`10^{-22}`$) and the near-end torus with its own Jacobian
       ($`3\times10^{-9}`$), and confirmed $`K`$ for general $`s`$ and the
       congruence. The far tori were not recomputed independently.

9. *The corner tori at $`\eta=0`$: the torsion is genuine.*
   - *The cycles.* The corner tori of part 8 are compact chains of position
     space. Each closes on the cover where $`\log z`$ is single-valued, since
     the transverse circle collapses at the cap. So each is a twisted cycle
     at $`\eta=0`$.
     - There are six: $`N`$ at $`x_2`$, $`F_1,F_2`$ at $`x_3`$, and their images
       $`gN`$ at $`x_4`$ and $`gF_1,gF_2`$ at $`x_1`$. Here $`g`$ is the proper
       orthochronous isometry $`x_i\mapsto x_{i+2}`$.
     - They descend to the Baikov space. Every window form is odd under the
       reflection $`R`$ in the hyperplane of $`x_1,\dots,x_4`$: $`w`$ changes
       sign and the $`x_{0i}^2`$ do not. So a torus $`C`$ and the odd cycle
       $`(C-R_*C)/2`$ have the same periods.
     - The parity lemma of part 7 holds for $`k`$-cycles. $`R`$ acts
       trivially on $`D=\{\nu=0\}`$ and on the local system there, and by
       $`-1`$ on the normal bundle. That is a complex scalar, so the Thom class
       is invariant, and the intersection class of an odd cycle in
       $`H_{k-2}(D)`$ vanishes.
     - So the odd cycle is homologous to an odd cycle avoiding $`D`$, which
       descends to a compact cycle of the Baikov space. That the tori meet
       $`D`$ in a real 3-dimensional set does not matter: the argument is
       about classes (internal review).
   - *The result* (run 17, criteria fixed before it). On each torus the
     period of $`\tau_a`$ is $`\sigma_a(\text{corner})`$ times that of
     $`z^{p+1}w`$. Here $`\sigma=(0,-1)`$ at $`x_2`$, $`(1,0)`$ at $`x_3`$,
     $`(0,1)`$ at $`x_4`$ and $`(-1,0)`$ at $`x_1`$.
     - Measured to about $`10^{-11}`$ at $`p=0.3`$ (angle 1.1) and at
       $`p=0.13+0.07i`$ (angle 1.5).
     - *Why it is exact, not $`\sigma_a(\text{corner})+O(R)`$* (internal
       review).
       - In the coordinates of Lemma T1 the form has simple poles at
         $`\beta=0`$ and $`y=0`$. The torus period is an iterated residue
         there, followed by an integral over the fibre $`\{\beta=y=0\}`$ (the
         $`x`$-loop times the transverse circle).
       - That fibre maps to the corner point. So a weight regular at the
         corner contributes exactly its value there.
       - The same mechanism gives $`K=1`$ on the near fibre and $`K\equiv-z`$
         on the far fibres. Hence $`R_N(q)=M[\varphi_q]/M[z^{p+1}]`$ and
         $`R_F(q)=-M[z\varphi_q]/M[z^{p+1}]`$, which give the closed forms of
         run 16 and its determinant.
       - Confirmed at two torus radii, a factor 4 apart, with no change.
     - The period of $`z^{p+1}w`$ on each torus is
       $`\pm(2\pi i)^4M[z^{p+1}]\ne0`$.
     - The matrix of periods of $`z^{p+1}w,v_{p-1},v_p,\tau_1,\tau_2`$ on the
       six tori has rank 4. Its fourth singular value is 0.058 and 0.019 of
       the first at the two points, and the fifth is below $`10^{-9}`$.
     - Its null vector is the first-order relation
       $`((1+p),\,p(1-p)^2,\,2p^3,\,0,\,0)`$, to $`10^{-9}`$.
   - *Consequences.*
     1. $`\tau_1`$ and $`\tau_2`$ are not exact at $`\eta=0`$. The window's two
        extra classes are genuine.
     2. At $`\eta=0`$, $`H^4`$ has dimension at least 4.
        - $`v_{p-1}(0)`$, $`v_p(0)`$, $`\tau_1`$ and $`\tau_2`$ are independent,
          and $`Y`$ is the only relation among the five forms on these
          cycles.
        - This is the full cohomology, by explicit cycles, not a window.
     3. In the family, $`\eta\tau_a=\nabla_\eta\xi_a/(2c_a)`$ is exact. So
        $`[\tau_a]`$ is $`\eta`$-torsion of $`H^4`$ of the family, and is
        nonzero at $`\eta=0`$.
        - Part 7's route needed three conditions. Two of them are no longer
          needed: $`H^2=0`$ at $`\eta=0`$, and torsion of order $`\eta`$.
        - If $`H^4`$ has dimension 3 for $`\eta\ne0`$ (concentration in
          degree 4, with $`\chi=3`$), the cohomology jumps at $`\eta=0`$, from
          3 to at least 4.
        - Suppose moreover that $`H^4`$ of the family is finitely generated
          over the local ring at $`\eta=0`$ (expected for this Mellin-type
          family; not checked here). Then it is $`\mathcal O^r`$ plus
          torsion summands $`\mathcal O/(\eta^{k_i})`$.
        - Modulo $`\eta H^4`$ the $`\tau_a`$ span two dimensions of the
          simple-torsion part. So there are at least two summands
          $`\mathcal O/(\eta)`$, and the dimension at $`\eta=0`$ is at least
          $`r+2`$. That is 5, the window's count, if the generic dimension $`r`$
          is 3.
        - Part 13 (Lemma L) proves at least 5 on the Betti side, where
          finiteness is automatic, and part 16 exactly 5 at three points; the value does not depend on $`t/s`$ (part 18).
     4. For the frame of part 8:
        - $`v_{p-1}(0)`$ and $`v_p(0)`$ are independent in the full cohomology
          at $`\eta=0`$, and independent of the torsion.
        - A single corner torus is not the value at $`\eta=0`$ of a closed
          family with continuous periods, since such a value pairs to zero
          with $`\tau_a`$. The hypothesis of part 8 is for the sum over both
          edge pieces. That sum does pair to zero with $`\tau_a`$, because
          $`\sigma_a`$ changes sign under $`g`$.
        - The sums $`N+gN`$ and $`F_1+gF_1`$ pair with $`(v_{p-1},v_p)`$
          through a nonsingular matrix. The determinant of the ratios is
          $`-(1+p)/(p^3(1-p)^2)`$ (run 16, to $`1.5\times10^{-8}`$).
        - So two of the frame's three directions are dual to the cycle
          lattice, if those sums lie in it.
   - *What it does not settle.*
     - The third direction. Its value at $`\eta=0`$ is
       $`F_3(0)=-d\log G\wedge\psi`$, with $`\psi`$ a primitive of $`Y`$ at
       $`\eta=0`$. No conceptual primitive is known (part 5; part 12
       explains the exactness up to one coefficient). The window
       gives an explicit one, but its periods on the tori are not computed.
       Its double pole needs none of them (part 10).
     - Concentration for $`\eta\ne0`$, and with it whether the dimension
       there is exactly 3. Part 11 proves both for $`2\eta\notin\mathbb Z`$,
       and part 14 for $`\eta\in\tfrac12+\mathbb Z`$ ($`p\notin\mathbb Z`$).
     - That the corner sums lie in the cycle lattice.
   - *Checks* (criteria fixed before each run; `corner_torus_period_matrix`).
     - Run 16: on $`N`$ and $`F`$ the ratios match closed forms, to
       $`10^{-8}`$ or better:
       - $`R_N(p)=-(1+p)/p^2`$ and $`R_F(p)=-1/p`$;
       - $`R_N(p-1)=(1+p)(2p-1)/(p(1-p)^2)`$ and $`R_F(p-1)=(2p+1)/(p(p-1))`$.
     - Run 16 also predicted that the torsion pairs to zero with each
       torus. That failed. Its premise, that each torus is the value of a
       closed family, was wrong; it is recorded, and run 17 was set up from
       it.
     - The test runs `corner_torus_period_matrix` on a coarse grid, with
       criteria $`10^{-5}`$.
     - Reviewed internally (review 15), with corrections:
       - the parity lemma stated for $`k`$-cycles;
       - the residue explanation of the exact values;
       - the wording of the torsion summands;
       - part 8's hypothesis stated with $`\eta^2`$ and the weights.

       The review computed the near tori with its own code at two radii and
       the far tori at two radius pairs, and it rebuilt the period matrix
       (rank 4, null vector to $`2\times10^{-9}`$). It also computed one
       second-piece torus directly on the mapped chain. Against the weight
       pullback this agreed to $`3\times10^{-9}`$, which missed the review's
       own tolerance of $`10^{-9}`$; the excess is finite-difference noise.
       That failure is recorded.

10. *The third direction at the double pole.*
    - *Two functionals.* For a window form $`F`$ that does not depend on
      $`\eta`$, let $`D_\Sigma(F)`$ be the $`\eta^{-2}`$ coefficient of its
      Lorentzian period. Let $`D_T(F)=A(F)+A(g^*F)`$, the corner tori over both
      edge pieces with the weights of part 8.
      - Both vanish on forms exact at $`\eta=0`$.
        - For $`D_T`$, the tori are closed at $`\eta=0`$.
        - For $`D_\Sigma`$: if $`F=\nabla_0\chi`$, the Lorentzian period of
          $`F`$ is $`-\eta`$ times that of $`d\log G\wedge\chi`$.
          - That is a finite sum of window forms, so its pole is at most
            double (part 6 holds at every level).
          - The sum is at levels $`-1,0`$ when $`\chi`$ is built from the
            window's integration-by-parts vectors, as everywhere here.
          - A $`\chi`$ that is algebraic on the Baikov space always exists,
            by Deligne's comparison.
        - For $`D_T`$, Stokes is applied on the Baikov space, to part 9's
          tori moved down there: $`\chi`$ can have poles at $`\nu=0`$ in
          position space.
      - Both vanish on the torsion: on $`\Sigma`$ because $`\tau_a`$ is exact
        for $`\eta\ne0`$, and on the tori by part 9.
      - So both are functionals on $`H^4`$ at $`\eta=0`$ modulo the torsion.
        Condition 2 as a class identity makes them proportional.
    - *The frame's third direction is among them.* $`F_3`$ has double pole
      $`D_\Sigma(F_3(0))`$, with $`F_3(0)=-d\log G\wedge\psi`$.
      - $`Y`$ is exact at $`\eta=0`$ by window relations, so $`\psi`$ is a
        combination of the window's integration-by-parts vectors.
      - So $`d\log G\wedge\psi`$ consists of window monomials, those already
        in the relations.
      - So the third direction needs no $`\eta^0`$ terms.
      - Reduction into the five classes below is not automatic.
        - $`F_3(0)`$ has 699 monomials, and 439 of them lie on the window's
          boundary, where the window does not reduce in general: its
          quotient at $`\eta=0`$ has dimension 942.
        - It does reduce. At $`(p,t)=(3/10,-17/10)`$, $`N=3`$:
          $`F_3(0)\equiv-\tfrac{169}{30}z^{p+1}w-\tfrac{12}{25}v_p-\tfrac{200}{51}\Phi_0`$,
          modulo the window's relations and the torsion. The coefficients
          at $`p=1/7`$ are $`-64/7`$, $`-9/49`$ and $`-140/17`$.
        - Two certificates (699 and 1831 terms), at two primes (internal
          review), differ only in the torsion.
        - The coefficient of $`\Phi_0`$ is not zero, so this part is needed.
      - So it suffices to check the proportionality on those five forms.
    - *A spanning set* (run 19, criteria fixed before it).
      - $`z^{p+1}w`$, $`v_p`$ and $`\Phi_0=z_1z_2\,z^pw`$, together with
        $`\tau_1,\tau_2`$, span the window's five classes at $`\eta=0`$. This
        holds in four windows: $`N=3`$ at three values of $`(p,t)`$, and
        $`N=4`$.
      - At random $`\eta`$, $`\Phi_0`$ lies in the span of the power forms:
        no extra class.
      - A first rule (run 18) looked for a third form with a double pole.
        It found none: $`z_1`$ and $`z_2`$, whose pole bound is 2, lie in the
        span of the other five. That is recorded as a failed selection.
    - *The three conditions.*
      - $`z^{p+1}w`$: the scalar identity $`4M[F]`$.
      - $`v_p`$: part 8, which is exact in closed form on both sides.
      - $`\Phi_0`$: $`D_\Sigma(\Phi_0)=0`$ by the pole bound (order at most 1).
        $`D_T(\Phi_0)=0`$ because $`z_1z_2`$ vanishes at all four corners
        (part 9's residue mechanism).
      - Measured (run 19) at $`p=0.3`$ on the square at angle 1.1 and at
        $`p=0.13+0.07i`$ at angle 2.1, with the tori on the grid $`n=12`$,
        $`n_\xi=24`$:
        - $`D_\Sigma(\Phi_0)/D_\Sigma(z^{p+1}w)`$ is $`7\times10^{-16}`$ and
          $`2\times10^{-15}`$. The simple pole is not zero: $`-0.452`$ and
          $`1.194+0.249i`$.
        - The tubes give $`2\times10^{-12}`$ and $`4\times10^{-12}`$, and no
          single torus exceeds $`3.1\times10^{-11}`$.
      - Controls on the same code paths: $`z^pw`$ gives
        $`c_0=M[z^p]/M[z^{p+1}]`$ on both sides.
        - The tubes agree to $`2.5\times10^{-9}`$ and $`1.9\times10^{-9}`$.
          On the function's default grid ($`n=8`$, $`n_\xi=16`$) it is
          $`1.05\times10^{-8}`$ and $`5.1\times10^{-9}`$.
        - The relabelling of `mb_box_general` agrees with
          `box_power_period` to $`10^{-27}`$.
      - The third direction on both sides. Part 8's ratio
        $`R_\Sigma(p)=-(1+2p)/(2p^2)`$ for $`v_p`$ holds on both sides, and
        $`\Phi_0`$ contributes nothing. So with the coefficients above,
        $`D(F_3(0))/D(z^{p+1}w)`$ is $`-41/30`$ at $`p=3/10`$ and $`-47/14`$ at
        $`p=1/7`$, on either side.
    - *What it settles.* At the double pole, condition 2 as a class identity
      imposes two conditions, the scalar identity and part 8's. Both hold.
      - The frame's third direction adds none. Nor does any form that the
        window reduces into these five classes: all the inner forms, and
        for instance $`z_2^2z^pw`$ and $`z_2^3z^pw`$.
      - So the double poles are consistent with the class identity in every
        direction the window sees.
    - *What it does not settle.*
      - That the window's forms span $`H^4`$ at $`\eta=0`$.
      - Anything beyond the double pole. The simple poles carry the
        remainder $`R`$, which this frame does not constrain. Part 13 shows
        that the class identity needs nothing beyond the double pole, under
        the tube hypothesis (T), or, where $`\dim H^4(0)=5`$, without it
        (Proposition T\*).
      - A proof of condition 2.
    - *Checks.* Criteria were fixed before runs 18, 19 and 20.
      - The test runs `third_direction_check` with the window at $`N=3`$ and
        the tori on a coarse grid, and separately the Mellin–Barnes value
        for $`z_1z^pw`$, which has odd $`|n|`$.
      - *The parity sign* (run 20). An unfinished internal review compared
        $`D_\Sigma`$ for $`z_1z^pw`$ and $`z_2z^pw`$ by Mellin–Barnes with
        the tubes. The magnitudes agreed and the signs did not. The cause
        is the sign in part 6, step 2: the Mellin–Barnes box needs the
        factor $`(-1)^{|n|}`$.
        - Run 20 tested this on five forms with pole bound 2:
          $`n=(1,0,0,0)`$, $`(0,0,0,1)`$, $`(2,0,0,0)`$, $`(3,0,0,0)`$ and
          $`(0,0,2,0)`$. The prediction comes from the residue mechanism of
          part 9, with the corner values $`z_1=s`$ at $`x_3`$, $`z_3=s`$ at
          $`x_1`$ and $`z_4=t`$ at $`x_2`$. It gives
          $`D(F)/D(z^{p+1}w)=s^kc_0/4`$ or $`tc_0/4`$.
        - With the sign, Mellin–Barnes agrees with the prediction to
          $`8\times10^{-15}`$ at both points, for all five forms. Without
          it the odd forms are off by a factor $`-1`$. The tubes agree to
          $`3.4\times10^{-9}`$ at $`p=0.3`$.
        - The earlier comparisons used $`|n|=0`$ or $`|n|=2`$ only
          ($`z^{p+1}w`$, $`z^pw`$, $`\Phi_0`$), so none of them changes.
          `third_direction_check` now carries the sign.
      - Reviewed internally (review 16), with corrections:
        - the reduction of $`F_3(0)`$ into the five classes, which the text
          had taken for granted (now checked, above);
        - the grid of run 19's tube values;
        - "every window form" in what it settles;
        - the level of $`\chi`$ in the exactness argument.
      - The review's own checks:
        - window ranks in three windows, and that the five classes are the
          span of the inner forms;
        - $`F_3(0)`$'s coordinates exactly, at two primes;
        - its own Mellin–Barnes evaluator, which agrees with
          `mb_box_general` to $`2\times10^{-30}`$.
      - The review's checks of the sign, independent of the tubes:
        - eight window relations at $`\eta=0.137`$, each with terms of both
          parities, vanish to $`3\times10^{-31}`$ with the sign, and are off
          by order 1 without it;
        - the exact window coordinates of $`z_1z^pw`$ and $`z_2z^pw`$ force
          $`13/12`$ and $`221/120`$ at $`(p,s,t)=(0.3,-1,-1.7)`$, and
          Mellin–Barnes gives both to $`10^{-14}`$;
        - at a third point ($`p=0.21+0.05i`$, angle 1.7) it checked new forms:
          $`z_2^3`$, $`z_3`$ and $`z_4^3`$ (odd), and $`z_2^2`$ (even), against
          $`t^3c_0/4`$, $`sc_0/4`$, $`t^3c_0/4`$ and $`t^2c_0/4`$.
          Mellin–Barnes agrees to $`2\times10^{-14}`$, and the tubes to
          $`3\times10^{-8}`$.
      - One of the review's own criteria failed. Rerun on the function's
        default grid, the $`c_0`$ control gave $`1.05\times10^{-8}`$ against
        its $`5\times10^{-9}`$. The quoted values are from run 19's finer
        grid, where they reproduce.

11. *The jump in $`H^4`$: concentration for $`2\eta\notin\mathbb Z`$.*

    **Proposition K.** For every $`p`$ and every $`\eta`$ with
    $`2\eta\notin\mathbb Z`$, the twisted cohomology of the Baikov space
    $`U_B=\{G\prod z_i\ne0\}\subset\mathbb C^4`$, with the twist
    $`G^{\eta-1/2}\prod z_i^{\beta_i}`$, is concentrated in degree 4, and
    $`\dim H^4=\chi(U_B)=3`$.

    *Corollary (the jump).* $`\dim H^4`$ is 3 for $`0<|\eta|<\tfrac12`$, and at
    least 4 at $`\eta=0`$ (part 9). So $`H^4`$ jumps at $`\eta=0`$, and so
    does $`H^3`$ (Proposition J).
    - Of part 7's three conditions, this is the one that was left.
    - The other two ($`H^2=0`$ at $`\eta=0`$, and torsion of order $`\eta`$)
      are not needed for the jump: part 9 shows directly that $`\tau_a`$ is
      not exact at $`\eta=0`$.

    *Proof.* By Deligne's comparison theorem (Deligne, LNM 163, chapter II)
    it is enough to prove this for the local system $`L`$ of the twist.
    - $`L`$ has monodromy $`e^{2\pi i\beta_i}`$ about $`z_i=0`$ and
      $`\lambda_G=e^{2\pi i(\eta-1/2)}`$ about $`G=0`$.
    - The flat sections of $`\nabla_\eta`$ have the inverse monodromies.
      The conditions below are invariant under inversion.

    1. *Reduction to infinity.* Let $`i':U_B\to\mathbb C^4`$ and
       $`\iota:\mathbb C^4\to\mathbb P^4`$ be the inclusions, and put
       $`F=Ri'_*L`$.
       - $`F[4]`$ is perverse: $`L[4]`$ is perverse, and $`i'`$ (the
         complement of a hypersurface) is affine and quasi-finite
         (Beilinson–Bernstein–Deligne, section 4.1).
       - $`\mathbb C^4`$ is affine. So $`H^k(\mathbb C^4,F[4])=0`$ for
         $`k>0`$ (Artin's vanishing theorem for perverse sheaves,
         Beilinson–Bernstein–Deligne, Théorème 4.1.1), and
         $`H^k_c(\mathbb C^4,F[4])=0`$ for $`k<0`$ (its dual).
       - Suppose the stalks of $`R\iota_*F`$ vanish at every point of the
         hyperplane at infinity $`H`$. Then $`R\iota_*F=\iota_!F`$, so
         $`H^k(U_B,L)=H^k(\mathbb C^4,F)=H^k_c(\mathbb C^4,F)`$ for every
         $`k`$, and both vanishing statements apply.
       - So $`H^k(U_B,L)=0`$ for $`k\ne4`$, and $`\dim H^4=\chi(U_B)`$.
    2. *The stalks at infinity.* The stalk at $`h\in H`$ is the cohomology
       of $`L`$ on $`B_h\cap U_B`$, for small balls $`B_h`$.
       - Along $`H`$, $`G`$ has order $`-2`$ and each $`z_i`$ order $`-1`$,
         and $`\sum\beta_i=-4`$. So the monodromy about $`H`$ is
         $`\lambda_H=e^{2\pi i(1-2\eta-\sum\beta_i)}=e^{-4\pi i\eta}`$. It is
         not 1 exactly when $`2\eta\notin\mathbb Z`$.
       - *Product points.* Suppose there are coordinates $`(a,y)`$ near $`h`$
         with $`H=\{a=0\}`$, and every other divisor through $`h`$ defined
         by an equation in $`y`$ alone.
         - Then $`B_h\cap U_B`$ is a punctured disc times a space $`W`$, and
           $`L`$ is an exterior product.
         - By Künneth its cohomology is that of the punctured disc with
           monodromy $`\lambda_H`$, tensored with that of $`W`$.
         - It vanishes, because $`\lambda_H\ne1`$.
       - *Every point of $`H`$ except five is a normal-crossing point* of
         $`H`$, the coordinate hyperplanes and $`\bar G`$ (the closure of
         $`G=0`$), so a product point. This rests on run 21's exact data,
         valid whenever $`st(s+t)\ne0`$:
         - $`\bar G`$ is a smooth quadric (rank 5). Its trace on $`H`$ is
           the cone $`G_2=0`$, of rank 3, with vertex
           $`P=[0:1:1:1:1]`$. So $`\bar G`$ is transversal to $`H`$ except at
           $`P`$.
         - The conics $`\{G_2=0,\ Z_i=0\}`$ are smooth.
         - On $`\{Z_1=Z_3=0\}`$ and $`\{Z_2=Z_4=0\}`$, $`G_2`$ has two simple
           roots.
         - On each adjacent line $`\{Z_i=Z_{i+1}=0\}`$ it has one double root
           $`h_{i,i+1}`$, the edge's point at infinity. It is where the
           quadric's tangency to the plane $`z_i=z_{i+1}=0`$, along the image
           of the edge, reaches infinity.
         - The four coordinate points are not on $`\bar G`$.
       - *The edge points $`h_{i,i+1}`$.* $`\bar G`$ restricted to
         $`\{Z_i=Z_{i+1}=0\}`$ is the square of a linear form $`\lambda`$
         that is not a multiple of $`Z_0`$. For $`i=1`$,
         $`16\bar G=(stZ_0-tZ_3-sZ_4)^2`$ there, and similarly for the other
         three (`infinity_vanishing_data`).
         - So near $`h`$, in an affine chart,
           $`\bar G=\lambda^2+Z_iA+Z_{i+1}B`$. Up to one nonzero factor,
           $`A(h)`$ and $`B(h)`$ are $`\partial G_2/\partial Z_i(h)`$ and
           $`\partial G_2/\partial Z_{i+1}(h)`$.
         - These are $`\pm st^2(s+t)/32`$ or $`\pm s^2t(s+t)/32`$, never 0.
         - In the coordinates $`(a,\,Z_iA,\,Z_{i+1}B,\,\lambda)`$ the
           configuration is $`H`$ times
           $`\{b'=0\}\cup\{c'=0\}\cup\{\lambda^2+b'+c'=0\}`$: a product point.
       - *The vertex $`P`$.* No coordinate hyperplane passes through $`P`$.
         - $`\bar G`$ is smooth at $`P`$ and tangent to $`H`$, with
           $`\partial\bar G/\partial Z_0(P)=G_1(1,1,1,1)=-st(s+t)/4\ne0`$.
         - Its restriction to $`H`$ has a nondegenerate critical point at
           $`P`$: $`G_2`$ has rank 3, with kernel $`P`$.
         - By the Morse lemma there are coordinates near $`P`$ with
           $`H=\{z_0=0\}`$ and
           $`\bar G=\text{unit}\cdot(z_0-x_1^2-x_2^2-x_3^2)`$.
         - That model is invariant under
           $`t\cdot(z_0,x)=(t^2z_0,tx)`$, with finite stabilisers ($`\pm1`$ on
           $`x=0`$). A generic orbit circle winds twice about each divisor,
           so its monodromy is $`(\lambda_H\lambda_G)^2=e^{-4\pi i\eta}`$. On
           the orbits with stabiliser $`\pm1`$ the monodromy is a square root
           of that.
         - If it is not 1, every orbit circle has nontrivial monodromy. The
           Leray sequence of the (proper) quotient by the circle then gives
           zero.
         - The weighted balls are cofinal, so the stalk at $`P`$ vanishes.
    3. *The Euler characteristic.* By inclusion–exclusion over the coordinate
       strata,
       $`\chi(U_B)=-\sum_S(-1)^{|S|}\chi(Q_S)`$, with
       $`Q_S=\{G=0\}\cap\{z_i=0,\ i\in S\}`$.
       - Each $`\chi(Q_S)`$ is the closure's minus that of its part at
         infinity. Both are read from exact ranks: a quadric of rank $`r`$ in
         $`\mathbb P^n`$ has $`\chi=(n-r+1)+\chi_r`$, where $`\chi_r`$ is the
         Euler characteristic of a smooth quadric in $`\mathbb P^{r-1}`$.
       - The values:
         - $`Q_\emptyset`$: 1;
         - $`Q_i`$: 1 (cones with vertex at a corner);
         - $`Q_{i,i+1}`$: 1 (double lines);
         - $`Q_{13}`$, $`Q_{24}`$: 0;
         - the four triple strata: 1 each (double points);
         - $`Q_{1234}`$: empty.
       - The total is 3. It agrees with the critical-point count
         (`critical_point_count`), which this does not use.
         $`\blacksquare`$

    *Remarks.*
    - $`p`$ plays no part. The condition $`2\eta\notin\mathbb Z`$ is
      non-resonance at infinity.
    - The cohomology depends only on $`\eta`$ modulo 1. Multiplication by
      $`G`$, a unit on $`U_B`$, is an isomorphism of complexes from
      $`\nabla_{\eta+1}`$ to $`\nabla_\eta`$ (internal review).
      - So at every integer $`\eta`$, $`H^3\ne0`$ and $`\dim H^4\ge4`$, as at
        $`\eta=0`$.
      - The proposition covers $`\eta\notin\tfrac12\mathbb Z`$. Part 14
        covers $`\eta\in\tfrac12+\mathbb Z`$ for $`p\notin\mathbb Z`$
        (Proposition K′).
    - At $`\eta=0`$, $`\lambda_H=1`$, and the stalks at infinity need not
      vanish. By part 9 they do not all vanish: otherwise the dimension
      would be 3.

    *What it does not settle.*
    - The dimension at $`\eta=0`$. There $`\chi=3`$ as well. $`H^0=0`$,
      since $`\lambda_G=-1`$ makes $`L`$ nontrivial, and $`H^k=0`$ for $`k>4`$,
      since $`U_B`$ is affine. So
      $`\dim H^4(0)=3+h^3-h^2+h^1\ge5-h^2`$, using $`h^3\ge2`$
      (Proposition J).
      - So $`H^2=0`$ at $`\eta=0`$ would give at least 5. Part 9 gives at
        least 4.
      - Nothing here bounds it above. The window's 5 bounds only the span
        of the window forms.
      - Part 13 (Lemma L) proves at least 5 without $`H^2=0`$, and part 15
        (Proposition M) at most 20, with $`H^1=0`$ and $`\dim H^2\le1`$.
        Part 16 (Proposition N) computes exactly 5 at
        $`(s,t,p)=(-1,-3,\tfrac14)`$, and so, at $`t/s=3`$, for all but
        finitely many $`p`$ modulo 1.
    - Whether the window forms span $`H^4`$ at $`\eta=0`$ (they do if the
      dimension is 5, as part 15's finite-field test suggests, and so they
      do at the points of part 16).

    *Checks* (run 21, criteria fixed before it).
    - The exact data above hold for symbolic $`s,t`$ with $`st(s+t)\ne0`$:
      - rank 3 and kernel $`(1,1,1,1)`$ for $`G_2`$;
      - $`G_1(P)`$;
      - $`\det\bar G=s^4t^4(s+t)^4/65536`$;
      - the four conic determinants $`-s^2t^2(s+t)^2/1024`$;
      - the discriminants on the opposite lines, $`s^2t(s+t)/16`$ and
        $`st^2(s+t)/16`$;
      - the four double roots and the derivatives there;
      - the sixteen strata, total 3.
    - Consistency check: the window ($`N=3`$, $`p=3/10`$) has inner span 3
      at $`\eta=1/3,\ -1/5,\ 2/7,\ 7/10`$. The window rank is an upper bound
      on the true span, so this check could not refute the proposition.
    - Exploratory, outside the proposition. The window's span is 5 at
      $`\eta=\pm1`$, which by the periodicity is the same case as
      $`\eta=0`$. It is 0 at $`\eta=1/2`$: there the twist of $`G`$ is
      trivial, and the level-0 forms are forms on the torus with a
      nontrivial character.
      - At $`\eta=3/2`$, the same case as $`\eta=1/2`$, an internal review
        predicted span 0, and the window gave 3. That prediction failed.
      - The cause: the window takes primitives only at levels 0 and 1, so
        it misses the relations needed there. Its spans at
        $`2\eta\in\mathbb Z`$ are upper bounds only.
      - Part 14 shows that the true span is 0 at both $`\eta=1/2`$ and
        $`\eta=3/2`$: those forms are exact there. The 3 is the window's.
        The failure stays recorded, as a failed prediction of the window's
        output.
    - The test runs `infinity_vanishing_data`. It also checks that every
      determinant is a constant times powers of $`s`$, $`t`$ and $`s+t`$, and
      that $`\bar G`$ is a perfect square on the four adjacent planes.
    - Reviewed internally (review 17), with corrections:
      - the periodicity in $`\eta`$;
      - no upper bound at $`\eta=0`$;
      - the source of the perfect square at the edge points;
      - why $`H^0=0`$;
      - the citations.
    - The review found no error in the proposition or its proof. Its own
      checks:
      - the exact data with its own code;
      - the classification of points at infinity, through all principal
        minors of $`G_2`$;
      - the product structure at the edge points to all orders, and the
        model at $`P`$ exactly (the Morse lemma is not needed);
      - the orbit monodromies numerically at $`\eta=0.3`$ and $`-0.17`$, to
        $`10^{-13}`$.
    - Its independent checks of $`\chi=3`$:
      - point counts over $`\mathbb F_\ell`$ at 18 pairs (prime, $`(s,t)`$).
        All fit $`\ell^4-5\ell^3+10\ell^2-10\ell+5+e_{13}+e_{24}`$, with
        $`e_{13},e_{24}`$ the Legendre symbols of $`t(s+t)`$ and $`s(s+t)`$.
        This gives 3 at $`\ell=1`$, and is evidence, not proof.
      - critical-point counts at four random exponent vectors.

12. *Why $`(K+z)\tilde gw`$ is exact: the corner tori, up to one direction.*
    Part 5 reduced the first-order relation to the exactness of
    $`(K+z)\tilde gw`$ at $`\eta=0`$, certified by integration by parts. This
    part explains it up to one number.

    1. *Every corner torus annihilates it, one by one.* By part 9's residue
       mechanism, a torus period sees the weight restricted to its fibre:
       $`K`$ is 1 on the near fibres and acts as $`-z`$ on the far ones. So:
       - On the near tori $`N`$, $`gN`$: $`K+z`$ becomes $`1+z`$, and
         $`(1+z)\tilde g=z\,h'(z)`$ with $`h=z^{p-1}(1+z)^2`$. Since $`h`$
         vanishes at $`z=-1`$ on both sheets, $`M[z\,h']=0`$ (Proposition S).
       - On the far tori $`F_1,F_2,gF_1,gF_2`$: $`K+z`$ becomes 0.
       - The same holds for $`Y`$: at $`\eta=0`$ it is $`p(K+z)\tilde gw`$
         modulo exact forms (part 5). This is why $`Y`$ is the null vector
         of part 9's torus period matrix.
    2. *What is left.* $`(K+z)\tilde gw`$ is an inner window form, and the
       inner forms reduce into the five classes $`z^{p+1}w`$, $`v_p`$,
       $`\tau_1`$, $`\tau_2`$, $`\Phi_0`$ (part 10).
       - The torus pairing is nondegenerate on the first four (run 17) and
         zero on $`\Phi_0`$.
       - So, at $`\eta=0`$, $`(K+z)\tilde gw\equiv d\,\Phi_0`$ for one number
         $`d`$. Exactness is $`d=0`$.
       - The reduction into the five classes is the window's, at the sampled
         points. The tori fix four of its five coordinates.
       - The pairing is in fact exact. Each near torus gives the row
         $`(1,-(1+p)/p^2,0,\mp1)`$ and each far torus $`(1,-1/p,\pm1,0)`$, in
         units of the period of $`z^{p+1}w`$ (with $`\tau_1,\tau_2`$ last). A
         $`4\times4`$ minor is $`\pm4/p^2`$, so the pairing is nondegenerate
         for every $`p`$ (internal review 18).
    3. *How $`d=0`$ is known.*
       - The window certificate gives it directly.
       - If $`\dim H^4=4`$ at $`\eta=0`$, then $`\Phi_0`$ is exact (it would
         be a combination of the four with zero torus periods). Then 1 and 2
         prove the exactness outright.
       - Otherwise $`\Phi_0`$ is not exact. That needs
         $`\dim H^4\ge5`$ (part 15: at most 20).
         - Then $`d=0`$ needs a cycle that sees $`\Phi_0`$. No corner torus
           does, and neither does the double pole (part 10).
         - Whether $`\Phi_0`$ is exact is open, like the dimension (part 11),
           but the two questions are not equivalent: the window's
           independence holds only modulo its own relations.
       - Part 13 settles it: $`\Phi_0`$ is not exact (Proposition Φ). The
         hard-region cycle sees $`\Phi_0`$ and not $`(K+z)\tilde gw`$, so
         the exactness is explained by cycles wherever $`(K+z)\tilde gw`$
         lies in the span of the five classes.
    4. *Symmetry does not decide $`d`$.*
       - The reflections $`z_1\leftrightarrow z_3`$ and
         $`z_2\leftrightarrow z_4`$ preserve $`G`$, $`z`$, $`K`$, the twist
         and the set of tori. As maps of forms they carry the sign of
         $`d^4z`$.
       - The fifth class is odd under both, as are $`z^{p+1}w`$, $`v_p`$ and
         $`(K+z)\tilde gw`$ (runs 24 and 24b). It is even under their
         product $`g`$.
       - Two registered predictions that it has the opposite parity to
         $`(K+z)\tilde gw`$ failed: run 24 predicted odd under $`g`$, and run
         24b even under $`z_1\leftrightarrow z_3`$. Both are recorded.
       - The other dihedral elements send $`z\to1/z`$, so they relate $`p`$ to
         $`-p`$ and give no constraint. Complex conjugation, for real data,
         only makes $`d`$ real (internal review 18).
    5. *The equivariant primitives and the frame's degeneracy.* In the basis
       $`z_i\partial_{z_i}`$,
       $`Z=\frac{1-K}{2(1+z)}E-\tfrac12(z_1\partial_1+z_3\partial_3)`$, with $`E`$
       the Euler field. So the pole of $`Z`$ at $`z=-1`$ lies along $`E`$.
       - Hence $`\det[(1+z)Z,V_1,V_2,E]=-2(1+z)`$ for every $`s,t`$. The
         natural frame degenerates exactly on $`z=-1`$, the light cones of
         the two quadruple-cut points.
       - Registered searches for a primitive in the frame failed:
         - $`Z`$, $`V_1`$, $`V_2`$, with Laurent coefficients and one power
           of $`1/G`$, up to exponent 2;
         - the same with the odd generator, which acts on the Baikov space
           as $`GE`$;
         - the same with $`E`$, at exponent 1;
         - the same with the regular companion
           $`-\tfrac12(z_1\partial_1+z_3\partial_3)`$ of $`Z`$, with
           coefficients $`z^{p+k}`$, $`|k|\le1`$, at exponent 1.
       - Each failure excludes a primitive in that space, at one point,
         modulo one prime: evidence, not proof.
       - The spaces are not subspaces of the general one at the same
         exponent bound, nor the reverse. So comparing with the general
         search cannot identify the cause. The frame's degeneracy is
         suggested, not proved, to be the obstruction.
       - Supporting that: at exponent 2, the frame with $`E`$ fails, while the
         frame with the regular companion and free coefficients succeeds
         (internal review 18).
       - A regular primitive does exist with exponents in $`[-1,1]^4`$ and no
         $`1/G`$, from all four fields $`z_i\partial_i`$. This was verified
         exactly at $`(p,s,t)=(3/10,-1,-17/10)`$. The smallest found has 82
         terms.
       - That search's registered control (the torsion relation) failed at
         exponent 1, because $`\sigma_1`$ raises the exponents, and passed at
         exponent 2. Recorded.
    6. *What it settles.* Why no corner torus can distinguish
       $`(K+z)\tilde gw`$ from 0, and that the unexplained part of its
       exactness is one coefficient, tied to the open dimension at
       $`\eta=0`$.
    7. *What it does not settle.* $`d=0`$ without the certificate (now
       given by part 13, Proposition Φ).

    *Checks* (runs 22 to 24b, criteria fixed before each).
    - Run 23: the six single-torus ratios are at most $`2.0\times10^{-11}`$
      and $`1.2\times10^{-11}`$, at $`p=0.3`$ (angle 1.1) and
      $`p=0.13+0.07i`$ (angle 2.1). Grid $`n=12`$, $`n_\xi=24`$.
      - Control: $`Kz^pw`$ gives the period of $`z^pw`$ on the near tori. On
        the far tori it gives the period of $`-z^{p+1}w`$: a ratio
        $`p/(p+1)`$ to $`z^pw`$.
    - Runs 24 and 24b: windows $`N=3`$ at $`(p,t)=(3/10,-17/10)`$ and
      $`(1/7,-17/10)`$. $`(K+z)\tilde gw`$ reduces to zero in both.
    - Run 22: the frame searches E1, E2, E4, E5 all failed. The general
      search E3 succeeded, as predicted.
    - The test checks the single-torus ratios on a coarse grid
      (`third_direction_check`). It also checks the normalisation of $`K`$:
      the ratio $`Kz^pw/z^pw`$ is 1 on the near tori and $`p/(p+1)`$ on the far
      ones.
    - Reviewed internally (review 18), with corrections:
      - run 24's prediction was misdescribed;
      - the logic of item 3 (no upper bound on the dimension);
      - the normalisation of $`K`$ in part 5;
      - the scope of the frame searches;
      - the README's causal claim.
    - The review's own checks:
      - a third point ($`p=0.37-0.11i`$, angle 1.3), where the largest
        single-torus ratio is $`2.4\times10^{-11}`$;
      - a control with a wrong coefficient, which gives exactly
        $`-\delta/p`$ on the near tori;
      - larger torus radii, with no $`O(R)`$ term;
      - a new window, $`(p,t)=(2/9,-13/7)`$, with the parities confirmed;
      - the frame identities symbolically;
      - the 82-term primitive, exactly.

13. *The cycle lattice, the hard-region cycle, and the class identity under one hypothesis.*
    Parts 8 to 12 compared double poles on forms. This part turns the
    comparison into a statement about classes.

    *Notation and scope.*
    - The weight is $`z^p`$ with $`p\notin\mathbb Z`$, and both diagonals
      are spacelike. Everything is in the Baikov space; Lemma P carries it
      to position space with the factor $`c_\eta=\pi^{\eta+1/2}/\Gamma(\eta+\tfrac12)`$,
      finite and nonzero at $`\eta=0`$.
    - $`\mathcal O`$ is the ring of germs of holomorphic functions of $`\eta`$
      at 0.
    - $`L_{\mathcal O}`$ is the local system of free rank-one
      $`\mathcal O`$-modules on $`U_B`$ generated by
      $`u=G^{\eta-1/2}\prod_iz_i^{\beta_i}`$.
    - $`\Lambda=H_4(U_B,L_{\mathcal O})`$ is the lattice of holomorphic
      families of compact twisted cycles.
    - $`H_4(0)`$ and $`H^4(0)`$ are the twisted homology and the algebraic de
      Rham cohomology at $`\eta=0`$. The cycles carry $`L_u`$ and the forms
      use $`\nabla=d+d\log u`$, so the two are dual, by Deligne's comparison
      and universal coefficients over $`\mathbb C`$. For a family $`c`$,
      $`c(0)`$ means its value at $`\eta=0`$.
    - $`[\Sigma]`$ is the class with the continued Lorentzian periods
      (part 6, step 1): the Euclidean class, equal to the Lorentzian one at
      every $`T>0`$. That the Lorentzian chain itself has this class is the
      chain-level route.

    1. **Lemma L (the cycle lattice).**
       1. $`\Lambda`$ is free of rank 3.
       2. Reduction at $`\eta=0`$ embeds $`\Lambda/\eta\Lambda`$ in $`H_4(0)`$.
          The cokernel is the $`\eta`$-torsion of $`H_3(U_B,L_{\mathcal O})`$.
       3. $`\tau_1`$ and $`\tau_2`$ vanish on $`\Lambda/\eta\Lambda`$.
       4. $`\dim H^4(0)=3+t`$, with $`t`$ the number of cyclic summands of
          the torsion module $`H_3(U_B,L_{\mathcal O})`$, and $`t\ge2`$. So
          $`\dim H^4(0)\ge5`$.

       *Proof.*
       - $`U_B`$ is a smooth affine variety of dimension 4. So it has the
         homotopy type of a CW complex of dimension at most 4
         (Andreotti–Frankel). The complex is finite: the distance function
         in their proof is algebraic, with finitely many critical points.
       - Its cellular chains with coefficients in the local system over
         the ring of holomorphic functions on a small disc around
         $`\eta=0`$ form a complex of free modules of finite rank, with
         boundary matrices holomorphic in $`\eta`$. Let $`C`$ be its
         localisation at 0; $`C_k=0`$ for $`k>4`$.
       - $`H_4(C)=\ker\partial_4`$ is a submodule of a free module over a
         principal ideal domain, so it is free. Its rank is
         $`\dim H_4(U_B,L_\eta)`$ for small $`\eta\ne0`$, by specialising the
         complex over the disc. That is 3, by Proposition K and duality.
       - Universal coefficients over $`\mathcal O`$ give
         $`0\to H_4(C)/\eta\to H_4(C\otimes\mathcal O/\eta)\to H_3(C)[\eta]\to0`$,
         and $`C\otimes\mathcal O/\eta`$ computes $`H_4(0)`$. That is 2.
       - For 3: $`\nabla_\eta\xi_a=2\eta c_a\tau_a`$, with $`\xi_a`$ regular
         on $`U_B`$ (Proposition J; $`V_a`$ is polynomial on the Baikov
         space). On a family $`C(\eta)\in\Lambda`$, Stokes gives
         $`\int_{C(\eta)}\tau_a=0`$ for $`\eta\ne0`$. The period is
         holomorphic at 0, so it vanishes at $`\eta=0`$ too.
       - For 4: $`H_3(C)\otimes\operatorname{Frac}\mathcal O=0`$ (Proposition
         K), so $`H_3(C)`$ is a finite torsion module and
         $`\dim H_3(C)[\eta]=t`$. On the corner tori the periods of
         $`\tau_1,\tau_2`$ have rank 2 (part 9), so the two are independent
         on $`H_4(0)`$. Their common kernel has codimension 2 and contains
         the three-dimensional $`\Lambda/\eta\Lambda`$. $`\blacksquare`$

       - This replaces part 9's route to "at least 5". That route assumed
         that the de Rham family is finitely generated. On the Betti side
         finiteness is automatic. Neither $`H^2=0`$ nor $`h^3\ge2`$ is used.

    2. **Lemma A (the hard-region cycle).** Fix $`s`$, and let $`x=t/s\to0`$.
       The family is locally trivial on a punctured disc around $`t=0`$
       ($`st(s+t)\ne0`$ there), so the monodromy $`M`$ around $`t=0`$ acts on
       $`\Lambda`$.
       1. $`M`$ has an eigenvalue $`\mu_A`$ once and an eigenvalue
          $`\mu_\lambda`$ twice (a Jordan block), with
          $`\mu_\lambda/\mu_A=e^{2\pi i(p+\eta)}`$.
          - $`\mu_A-\mu_\lambda`$ is a unit of $`\mathcal O`$. So
            $`\Lambda=\Lambda_A\oplus\Lambda_\lambda`$ over $`\mathcal O`$,
            with $`\Lambda_A=\ker(M-\mu_A)`$ of rank 1.
          - A generator $`e_A`$ of $`\Lambda_A`$ has $`e_A(0)\ne0`$ in
            $`H_4(0)`$.
       2. Close the one-fold Mellin–Barnes form of a period to the right
          ($`T<S`$).
          - Let $`A_\Sigma(F)`$ be the sum of the residues at the poles
            $`w=k`$ of $`\Gamma(-w)`$: the part of the period of $`[\Sigma]`$
            on $`F`$ that is single-valued at $`t=0`$ after a factor common
            to all forms. Call it the analytic part.
          - The other residues, at $`w=p-1+\eta+J`$, give $`x^{p+\eta}`$ times
            $`B+C\log x`$.
          - Then $`A_\Sigma(F)=\sigma_A(\eta)\langle e_A,F\rangle`$, with
            $`\sigma_A`$ independent of $`F`$ and of $`x`$.
          - For $`T>S`$, $`A_\Sigma`$ is the continuation along the positive
            axis. The only finite singularity of the box besides $`x=0`$ is
            $`x=-1`$, and the coefficient used below is a polynomial in
            $`T`$.
       3. For every algebraic form $`F`$, $`A_\Sigma(F)`$ has at most a
          simple pole at $`\eta=0`$.
       4. So $`\sigma_A`$ has at most a simple pole. On $`\Phi_0`$ the
          analytic part has exactly a simple pole. Hence $`\sigma_A`$ has a
          simple pole and $`\langle e_A(0),\Phi_0\rangle\ne0`$.

       *Proof.*
       1. *The splitting.*
          - The common factor is $`G(q)^{-\eta}`$, with
            $`G(q)=-st(s+t)/4`$, times the normalisations of $`z^p`$ and $`w`$.
            Levels differ by $`G(q)^{-m}`$, which is single-valued. After it,
            the analytic part is a power series in $`x`$, and the rest is
            $`x^{p+\eta}`$ times series and $`\log x`$. The two kinds of
            exponent never differ by an integer when $`p+\eta\notin\mathbb Z`$,
            so the eigenvalues do not mix.
          - $`[\Sigma]`$ has a nonzero $`\mu_A`$-component: the analytic part
            of $`\Phi_0`$ is not zero (computed in step 4 below).
          - It has a $`\mu_\lambda`$-component with a Jordan block of size at
            least 2: the period of $`z^pw`$ has a term in $`\log x`$, from the
            double pole in $`w`$ of $`\Gamma(\nu_1-\lambda-w)\Gamma(\nu_3-\lambda-w)`$
            ($`\nu_1=\nu_3`$).
          - These generalised eigenspaces have total dimension at least 3,
            the rank. So they are all of it, with multiplicities 1 and 2.
          - The characteristic polynomial of $`M`$ on $`\Lambda`$ has
            coefficients in $`\mathcal O`$, and its two factors have the
            resultant $`(\mu_A-\mu_\lambda)^2`$, a unit. Bézout's identity in
            $`\mathcal O[X]`$ splits $`\Lambda`$.
          - A direct summand is saturated, so $`e_A(0)\ne0`$ in
            $`\Lambda/\eta\Lambda`$, hence in $`H_4(0)`$ by Lemma L.
       2. *The analytic part.*
          - $`[\Sigma]`$ is a meromorphic section of $`\Lambda`$: its periods
            on the power forms, a basis for $`\eta\ne0`$, are meromorphic.
          - It is flat in $`x`$: at every $`T>0`$ it is the Euclidean class,
            whose Mellin–Barnes periods satisfy the Gauss–Manin equations
            (part 6, step 1).
          - Write $`[\Sigma]=\sigma_Ae_A+\Sigma_\lambda`$. The two terms have
            periods in different generalised eigenspaces of the monodromy,
            so this splitting of the period is the residue splitting.
          - The period of $`[\Sigma]`$ on every algebraic form is the
            Mellin–Barnes function times Baikov's constant (part 6, step 2).
       3. *At most a simple pole.*
          - The residue at $`w=k`$ is
            $`\frac{(-1)^k}{k!}\Gamma(\lambda+k)\Gamma(\nu_1-\lambda-k)\Gamma(\nu_3-\lambda-k)\Gamma(\nu_2+k)\Gamma(\nu_4+k)`$,
            times powers of $`S`$, $`T`$ and part 6's prefactor.
          - Here $`\lambda\in\mathbb Z-\eta`$ and $`\nu_i\in\pm p+\mathbb Z`$.
            Only $`\Gamma(\lambda+k)`$ can be singular at $`\eta=0`$: simply
            (the integer-type pinch of the pole bound), and for finitely
            many $`k`$. The series in $`k`$ converges for $`|x|<1`$.
          - The prefactor and Baikov's constant are finite (part 6, steps 2
            and 3).
       4. *The minimum.*
          - Some algebraic $`F_*`$ has $`\langle e_A(0),F_*\rangle\ne0`$, by
            step 1 and duality. So
            $`\operatorname{ord}\sigma_A=\operatorname{ord}A_\Sigma(F_*)\ge-1`$.
          - For $`\Phi_0`$ ($`n=(1,1,0,0)`$): $`\nu=(p,-p,1+p,1-p)`$ and
            $`\lambda=-\eta`$. At $`k=0`$ the factor $`\Gamma(-\eta)`$ has its
            pole and the others give 1. So the $`\eta^{-1}`$ coefficient of
            $`A_\Sigma(\Phi_0)`$ is $`-\pi^2`$ times the level-0 constant.
          - Then
            $`-1=\operatorname{ord}A_\Sigma(\Phi_0)=\operatorname{ord}\sigma_A+\operatorname{ord}\langle e_A,\Phi_0\rangle`$
            forces both orders. $`\blacksquare`$

       *The functional.* Let $`\ell(F)`$ be the $`\eta^{-1}`$ coefficient of
       $`A_\Sigma(F)`$.
       - It is a nonzero multiple of $`\langle e_A(0),F\rangle`$, so it
         vanishes on forms exact at $`\eta=0`$.
       - At level 0, with $`\nu=\nu_0-n`$, $`S=-s`$ and $`T=-t`$, in the
         normalisation of `window_box`:

         ```math
         \ell(n)=-\frac{\pi^2}{(|n|-1)!}\sum_{k+j=|n|-2}\frac{(\nu_2)_k(\nu_4)_k\,(\nu_1)_j(\nu_3)_j}{k!\,j!}\,T^kS^j ,
         ```

         and $`\ell(n)=0`$ for $`|n|\le1`$. Every form with $`|n|=2`$ has
         $`\ell=-\pi^2`$.
       - So $`e_A(0)`$ sees none of $`z^{p+1}w`$, $`v_{p-1}`$, $`v_p`$,
         $`\tau_1`$, $`\tau_2`$, nor $`(K+z)\tilde gw`$: all their monomials
         have $`|n|\le1`$. Among the window's five classes it sees only
         $`\Phi_0`$.

    3. **Proposition Φ.** At $`\eta=0`$, $`\Phi_0`$ is not exact, and
       $`v_{p-1}`$, $`v_p`$, $`\tau_1`$, $`\tau_2`$, $`\Phi_0`$ are independent
       in $`H^4(0)`$, for every $`p\notin\mathbb Z`$.

       *Proof.* Take a relation
       $`\varepsilon\Phi_0+\alpha v_{p-1}+\beta v_p+\gamma_1\tau_1+\gamma_2\tau_2=0`$
       in $`H^4(0)`$.
       - Pair it with $`e_A(0)`$. Only $`\Phi_0`$ is seen, and
         $`\langle e_A(0),\Phi_0\rangle\ne0`$ (Lemma A). So $`\varepsilon=0`$.
       - Pair it with the six corner tori. They see the other four
         independently (part 9): the null vector of the period matrix is
         $`Y`$, whose $`z^{p+1}w`$ entry, $`1+p`$, is not zero. So
         $`\alpha=\beta=\gamma_1=\gamma_2=0`$. $`\blacksquare`$

       - The set of parts 10 and 12, with $`z^{p+1}w`$ in place of
         $`v_{p-1}`$, is independent too, because the $`v_{p-1}`$ entry of
         $`Y`$, $`p(1-p)^2`$, is not zero.
       - *What it adds to part 12, item 3.* There, $`d`$ is the $`\Phi_0`$
         coordinate of $`(K+z)\tilde gw`$ in the window's reduction, which
         exists at the sampled points, where the window had certified the
         exactness directly. Now, for every $`(p,t)`$: wherever
         $`(K+z)\tilde gw`$ lies in the span of the five classes in
         $`H^4(0)`$, it is exact. The tori see it as zero (part 12, item 1),
         and so does $`e_A(0)`$, because all its monomials have $`|n|\le1`$.
         If $`\dim H^4(0)=5`$, that holds everywhere. It is 5 at the point
         of part 16 (Proposition N), and at its $`t/s`$ for all but finitely
         many $`p`$ modulo 1.
       - The exactness of $`Y`$, and with it that $`F_3`$ is a holomorphic
         family, is still certified by the window, at the sampled points.

    4. **Theorem C (the class identity under the tube hypothesis).**

       *Hypothesis (T).* Take the near and far tube sums over both edge
       pieces, in the Baikov space:
       $`T_{\rm near}(\eta)=\sum_{\text{near }c}T_c(\eta)`$ and
       $`T_{\rm far}(\eta)=\sum_{\text{far }c}\big(T^{(1)}_c(\eta)+T^{(2)}_c(\eta)\big)`$.
       1. They lie in $`\Lambda`$ after regularisation (locally finite to
          compact, for small $`\eta\ne0`$). By Lemma L and duality this is
          the same as: their periods on every algebraic form are holomorphic
          at $`\eta=0`$.
       2. At $`\eta=0`$ their periods on $`v_{p-1}`$, $`v_p`$ and $`\Phi_0`$
          are those of the torus sums $`N+gN`$ and $`F_1+F_2+gF_1+gF_2`$.

       *Statement.* Put

       ```math
       \mathcal T=\frac{T_{\rm near}}{(e^{2\pi i\eta}-1)^2}+\frac{T_{\rm far}}{(e^{4\pi i\eta}-1)(e^{2\pi i\eta}-1)} ,
       ```

       and let $`D_{\mathcal T}(F)`$ be the $`\eta^{-2}`$ coefficient of
       $`\langle\mathcal T,F\rangle`$. Let $`\kappa`$ be fixed by
       $`D_\Sigma(z^pw)=\kappa D_{\mathcal T}(z^pw)`$. Under (T),
       $`[\Sigma]-\kappa\mathcal T\in\eta^{-1}\Lambda`$.
       - In the normalisation of section 6, where the double pole
         $`4M[F]`$ is the image of the tube terms (Theorem G, and the tube
         periods of item 2 of *The Baikov frame*), $`\kappa=1`$.
       - This is the target of section 6 as a statement about classes: the
         class $`[R]=[\Sigma]-\kappa\mathcal T`$ lies in $`\eta^{-1}\Lambda`$,
         which means that its periods on every algebraic form have at most a
         simple pole. Section 6 also describes $`R`$ as chains; that is not
         addressed.

       *Proof.*
       1. $`X=[\Sigma]-\kappa\mathcal T`$ is a meromorphic section of
          $`\Lambda`$. Let $`k`$ be the least integer with
          $`\eta^kX\in\Lambda`$.
       2. $`k\le2`$.
          - Otherwise $`x=\eta^kX`$ has $`x(0)\ne0`$ in $`H_4(0)`$ (Lemma L).
            By duality some algebraic $`F`$ then gives $`\langle X,F\rangle`$
            a pole of order $`k\ge3`$.
          - But $`[\Sigma]`$ has at most double poles on every algebraic
            form: such forms are finite sums of window forms $`J(n,m)`$, all
            covered by part 6. So has $`\mathcal T`$, by (T).
       3. Put $`x=\eta^2X`$. Then
          $`\langle x(0),F\rangle=D_\Sigma(F)-\kappa D_{\mathcal T}(F)`$ for
          every $`F`$. Both functionals vanish on forms exact at $`\eta=0`$.
          The difference vanishes on $`v_{p-1}`$, $`v_p`$ and $`\Phi_0`$:
          - *The anchor.* $`z^pw`$ is in Theorem T's class, so by (T) and
            item 2 of *The Baikov frame*, $`D_{\mathcal T}`$ on it is the
            torus value. By the collapse (Proposition S),
            $`z^{p+1}w\equiv z^pw/c_p`$ at $`\eta=0`$, so
            $`D_\Sigma(z^{p+1}w)=\kappa D_{\mathcal T}(z^{p+1}w)`$.
          - $`v_p`$ and $`v_{p-1}`$: part 8, in closed form on both sides
            and for every $`p`$. Relative to $`z^{p+1}w`$, the
            Mellin–Barnes side is $`R_\Sigma(p)=-(1+2p)/(2p^2)`$ and
            $`R_\Sigma(p-1)=(2p^2-1)/(p(1-p)^2)`$. The torus side, from part
            9's residue rows, is $`(R_N+R_F)/2`$, which gives the same two
            values. (T) identifies $`D_{\mathcal T}`$ with these torus sums.
          - $`\Phi_0`$: $`D_\Sigma(\Phi_0)=0`$ by the pole bound, and the
            tori see it as zero (part 10).
       4. These three forms restrict to a basis of the dual of
          $`\Lambda/\eta\Lambda`$.
          - Take $`e_A(0)`$, $`T_{\rm near}(0)`$, $`T_{\rm far}(0)`$ in
            $`\Lambda/\eta\Lambda`$. On $`(v_{p-1},v_p,\Phi_0)`$ their period
            matrix has rows $`(0,0,c)`$, $`(n_1,n_2,0)`$, $`(f_1,f_2,0)`$.
          - $`c\ne0`$ by Lemma A.
          - The zeros in the third column hold because the tori see
            $`\Phi_0`$ as zero.
          - $`n_1f_2-n_2f_1\ne0`$: the determinant of the ratios is
            $`-(1+p)/(p^3(1-p)^2)`$, from part 9's exact residue rows ("Why
            it is exact").
          - The zeros in the first row are from the remark after Lemma A.
            Only $`c\ne0`$ is needed.
       5. So $`x(0)=0`$. Then $`\eta X\in\Lambda`$, and
          $`X\in\eta^{-1}\Lambda`$. $`\blacksquare`$

       *Remarks.*
       - (T) is part 8's hypothesis, stated for the near and far sums
         separately.
         - Its second clause holds for single tubes, for weights $`F(z)`$
           in Theorem T's class (item 2 of *The Baikov frame*). $`v_q`$ and
           $`\Phi_0`$ are not such weights. There the locally finite pieces
           could contribute at $`\eta=0`$, as they do for a single torus on
           $`\tau_a`$ (part 9).
         - Its first clause, membership in $`\Lambda`$, is not proved.
         - As stated, (T) is not well posed at the near ends: the tails of
           $`\tilde A_c`$ meet $`z_4=0`$ (item 5, run 37).
         - The regularisation from locally finite to compact assumes
           non-resonance on a compactification of $`U_B`$ for small
           $`\eta\ne0`$; Lemma C is for position space. That
           non-resonance holds (item 5, *Checks*).
       - *Without (T), if $`\dim H^4(0)=5`$* (proved as Proposition T\*,
         item 5).
         - Then $`\Lambda/\eta\Lambda`$ is the common kernel of $`\tau_1`$
           and $`\tau_2`$, which contains the torus sums.
         - The same argument then shows that the leading coefficient of
           $`[\Sigma]`$, $`(\eta^2[\Sigma])(0)`$, is $`\kappa`$ times the
           torus class
           $`(2\pi i)^{-2}\big(N+gN+\tfrac12(F_1+F_2+gF_1+gF_2)\big)`$ in
           $`H_4(0)`$.
         - So $`[\Sigma]\in\eta^{-2}c+\eta^{-1}\Lambda`$ for every holomorphic
           family $`c\in\Lambda`$ with that value.
         - The hypothesis holds at $`(s,t,p)=(-1,-3,\tfrac14)`$, and at
           $`t/s=3`$ and $`2`$ for all but finitely many $`p`$ modulo 1 (part 16,
           Proposition N and its extension in $`p`$).
       - Under (T), part 8's frame is dual to the lattice. Its third
         direction has a nonzero $`\Phi_0`$ coefficient at $`p=3/10`$ and
         $`p=1/7`$ (part 10). So $`e_A(0)`$ sees it, and the same matrix
         argument applies. That frame's third form is a holomorphic family
         only where the window certifies $`Y`$.
       - The double poles carry the whole proof. The simple poles of $`[R]`$
         are not constrained, as the target allows.
       - *What it does not settle.*
         - (T); as stated it is not well posed at the near ends (item 5).
         - The chain-level form of condition 2 (the ledger below).
         - The exact dimension at $`\eta=0`$ in general: at least 5 and at
           most 20 (part 15). It is 5 at
           $`p=\pm\tfrac14,\pm\tfrac13`$ and for all but finitely many $`p`$ modulo 1, at every $`t/s`$ (parts 16 and 18). The
           exceptional $`p`$ are not known.
         - Weights other than $`z^p`$, as classes. Proposition F gives
           identities of periods only.

    *Checks* (run 25, criteria fixed before it; `hard_region_functional`,
    `hard_region_part`, `hard_region_check`).
    - *H1, the test that could fail.*
      - The prediction: for every level-0 window form whose reduction at
        $`\eta=0`$ lies in the span of the five classes, the $`\Phi_0`$
        coordinate of the reduction equals $`\ell(F)/\ell(\Phi_0)`$, exactly
        modulo the prime.
      - Windows $`N=3`$ at $`(p,t)=(3/10,-17/10)`$, $`(2/9,-29/10)`$ and
        $`(1/7,-1/3)`$, both primes. Only the last has $`T<S`$.
      - The forms: the 81 inner forms and twelve outer ones.
      - Result: all 91 reducible forms agree, at every point and prime.
        Two outer forms, $`(2,1,1,1)`$ and $`(2,2,0,0)`$, do not reduce
        into the five in this window, as the criteria allowed. So
        $`|n|=4`$ is tested only on $`(1,1,1,1)`$, and $`|n|=5`$ not at all
        by this test.
    - *H2 (consistency), with the project's own evaluator.* The closed form
      against the sum of `mb_box_general`'s residues at $`w=k`$, at
      $`p=0.3`$, $`S=1`$, $`T=0.4`$, for five forms with $`|n|=2`$ to 4:
      agreement to $`9\times10^{-10}`$ or better. For $`|n|\le1`$ there is
      no simple pole.
    - *H3 (consistency).* For $`\Phi_0`$ at the same point, the simple
      pole of the full period, $`-3.4337789`$, is the analytic part's
      $`-\pi^2`$ plus the rest's $`6.4358255`$. The double poles vanish to
      $`10^{-12}`$. The first run of H2 and H3 was stopped by a time limit
      set on the command, before H3 finished; H3 was rerun unchanged.
    - The test checks the closed form, H1 at $`(1/7,-1/3)`$ for one prime,
      and the residue sum for $`\Phi_0`$.
    - Reviewed internally (review 19), with corrections:
      - step 3 of Theorem C now uses part 8's closed forms for
        $`v_{p-1}`$, not the relation $`Y`$, which is certified only at the
        sampled points;
      - the absolute normalisation is now explicit ($`\kappa`$);
      - what $`[\Sigma]`$ means, and that the statement is in the Baikov
        space;
      - the multiplicities in Lemma A, by the dimension count;
      - the flatness of $`[\Sigma]`$ in $`x`$, and the continuation to
        $`T>S`$;
      - the scope of Proposition Φ's remark on part 12, item 3;
      - the wording of (T), the finiteness of the CW complex, and the
        citations.
    - The review found no error. Its own checks, with criteria fixed
      before them:
      - the closed form re-derived from the integrand, against its own
        residue sum at 60 digits, $`p=5/13`$, eleven forms with $`|n|`$
        from 2 to 5 and negative entries: within $`8.5\times10^{-30}`$;
      - at most a simple pole of the analytic part at levels
        $`-2,-1,1,2`$, eight forms each;
      - H1 with its own relations and reduction at $`(3/11,-6/5)`$,
        $`(2/9,-13/7)`$ and $`(5/13,-3/7)`$: 81 of 81 inner forms at each.
        A control with a wrong functional gave 4 mismatches at each;
      - $`\ell`$ on all 9604 relations among level-0 forms in the window
        $`[-3,3]^4`$ (the derivative relations written at level 0), exactly
        over $`\mathbb Q`$, at two points: zero on every one. The control was
        nonzero on 2140.

    5. **Proposition T\* (the torus sums lift; Theorem C without (T)).**
       This proves the remark "Without (T), if $`\dim H^4(0)=5`$" after
       Theorem C and part 16's "What it gives", and reads that remark as
       Theorem C's conclusion for any lifts of the torus sums, so that the
       families of (T) are not needed. What is new is the proof: the
       dimension count, the descent of the tori, and their antisymmetry
       under $`g`$.

       *Statement.* Let $`(s,t)`$ be spacelike, $`p\notin\mathbb Z`$ and
       $`\dim H^4(0)=5`$. Then $`v_{p-1},v_p,\tau_1,\tau_2,\Phi_0`$ restrict at
       $`\eta=0`$ to a basis of $`H^4(0)`$ (Proposition Φ). Put
       $`S_{\rm near}=N+gN`$ and $`S_{\rm far}=F_1+F_2+gF_1+gF_2`$, the torus
       sums of part 9 as classes of $`H_4(0)`$ (part 9: the odd cycles on the
       double cover descend).
       1. The image of $`\Lambda/\eta\Lambda`$ in $`H_4(0)`$ is the common
          kernel of $`\tau_1`$ and $`\tau_2`$.
       2. $`S_{\rm near}`$ and $`S_{\rm far}`$ lie in it. So there are
          $`\gamma_{\rm near},\gamma_{\rm far}\in\Lambda`$ with
          $`\gamma_{\rm near}(0)=S_{\rm near}`$ and
          $`\gamma_{\rm far}(0)=S_{\rm far}`$.
       3. Any two such lifts differ by an element of $`\eta\Lambda`$. So

          ```math
          \mathcal T=\frac{\gamma_{\rm near}}{(e^{2\pi i\eta}-1)^2}+\frac{\gamma_{\rm far}}{(e^{4\pi i\eta}-1)(e^{2\pi i\eta}-1)}
          ```

          is well defined modulo $`\eta^{-1}\Lambda`$, and on every
          $`\eta`$-independent algebraic form
          $`D_{\mathcal T}(F)=\big(\langle S_{\rm near},F\rangle+\tfrac12\langle S_{\rm far},F\rangle\big)/(2\pi i)^2`$.
       4. (*Theorem C′*.) Let $`\kappa`$ be fixed by
          $`D_\Sigma(z^pw)=\kappa D_{\mathcal T}(z^pw)`$. Then
          $`[\Sigma]-\kappa\mathcal T\in\eta^{-1}\Lambda`$. Equivalently, in
          $`H_4(0)`$,

          ```math
          (\eta^2[\Sigma])(0)=\kappa\,(2\pi i)^{-2}\big(N+gN+\tfrac12(F_1+F_2+gF_1+gF_2)\big).
          ```

          In the normalisation of section 6, $`\kappa=1`$.

       *Proof.*
       1. - $`\Lambda`$ is free of rank 3 and
            $`\Lambda/\eta\Lambda\to H_4(0)`$ is injective (Lemma L: universal
            coefficients for the finite free complex over the discrete
            valuation ring $`\mathcal O`$). Directly: $`C_5=0`$, so
            $`\Lambda=\ker d_4\subset C_4`$; if $`\eta c\in\ker d_4`$ then
            $`d_4c=0`$, since $`C_3`$ is torsion-free. So $`\Lambda`$ is
            saturated in $`C_4`$. The image has dimension 3.
          - $`\tau_a=\nabla_\eta\xi_a/(2\eta c_a)`$, with $`\xi_a`$ regular on
            $`U_B`$, $`c_a\ne0`$, and $`\tau_a=\sigma_az^{p+1}w`$ independent of
            $`\eta`$ (part 7). For $`\gamma\in\Lambda`$,
            $`\langle\gamma,\tau_a\rangle\in\mathcal O`$, and for
            $`0<|\eta|<\varepsilon`$ it is
            $`\langle\gamma(\eta),\nabla_\eta\xi_a\rangle/(2\eta c_a)=0`$ by
            Stokes on a compact twisted cycle. So it vanishes identically, and
            $`\langle\gamma(0),\tau_a\rangle=0`$: the image lies in the common
            kernel.
          - $`\tau_1`$ and $`\tau_2`$ are independent in $`H^4(0)`$, and the
            pairing $`H_4(0)\times H^4(0)\to\mathbb C`$ is perfect (Deligne's
            comparison for the regular singular connection
            $`d+d\log u_0`$, and universal coefficients over $`\mathbb C`$). So
            the common kernel has dimension $`5-2=3`$, and the inclusion is an
            equality.
       2. - Here $`gX=g_*X`$, with the pushed-forward orientation and branch.
            $`g`$ is the rotation by $`\pi`$ in the plane of the two diagonals.
            That plane is spacelike, so $`g`$ is proper and orthochronous. It
            fixes the normal coordinate $`\nu`$ and commutes with
            $`\nu\to-\nu`$, so it acts on $`U_B`$ by $`z_i\to z_{i+2}`$, with
            $`g^*G=G`$, $`g^*z=z`$, $`g^*d^4z=d^4z`$ (the permutation
            $`(13)(24)`$ is even) and $`g^*u=u`$ ($`\beta_1=\beta_3`$,
            $`\beta_2=\beta_4`$).
          - These are the tori of section 6's second edge piece: $`g`$
            preserves $`w`$, the chain orientations and the $`-i0`$
            prescription (part 8), and the real-domain branch of $`z^p`$, a
            product of the $`(x_{0i}^2-i0)^{\pm p}`$, is $`g`$-invariant.
          - $`g^*\sigma_a=-\sigma_a`$ and $`g^*(z^{p+1}w)=z^{p+1}w`$, so
            $`g^*\tau_a=-\tau_a`$. For every cycle $`X`$,
            $`\langle g_*X,\tau_a\rangle=\langle X,g^*\tau_a\rangle=-\langle X,\tau_a\rangle`$.
            Hence $`\langle X+g_*X,\tau_a\rangle=0`$ for $`X=N,F_1,F_2`$, and
            the torus sums lie in the image by 1. Run 17's values
            ($`\sigma_a`$ at the corner, the opposite value at $`g(c_X)`$)
            agree with this, but are not needed.
       3. If $`\gamma(0)=\gamma'(0)`$, then $`\gamma-\gamma'`$ maps to 0 in
          $`H_4(0)`$, so it lies in $`\eta\Lambda`$ by injectivity. Both
          denominators are $`\eta^2`$ times units of $`\mathcal O`$:
          $`(e^{2\pi i\eta}-1)^2=(2\pi i\eta)^2(1+O(\eta))`$ and
          $`(e^{4\pi i\eta}-1)(e^{2\pi i\eta}-1)=2(2\pi i\eta)^2(1+O(\eta))`$.
          The coefficient follows, since $`\langle\gamma,F\rangle`$ is
          holomorphic with value $`\langle\gamma(0),F\rangle`$ at 0.
       4. Theorem C's proof, with $`\gamma_{\rm near}`$, $`\gamma_{\rm far}`$
          in place of $`T_{\rm near}`$, $`T_{\rm far}`$.
          - Step 1: $`X=[\Sigma]-\kappa\mathcal T`$ is a meromorphic section of
            $`\Lambda`$.
          - Step 2 ($`k\le2`$): $`[\Sigma]`$ has at most double poles on every
            algebraic form (part 6), and so has $`\mathcal T`$, because the
            lifts lie in $`\Lambda`$. This replaces clause 1 of (T).
          - Step 3: $`x=\eta^2X`$ lies in $`\Lambda`$, and
            $`\langle x(0),F\rangle=D_\Sigma(F)-\kappa D_{\mathcal T}(F)`$.
            - On $`z^pw`$ (the anchor): $`D_\Sigma=\kappa D_{\mathcal T}`$ by
              the definition of $`\kappa`$, and $`D_{\mathcal T}(z^pw)`$ is the
              torus value by 3. This replaces clause 2 of (T). Both
              functionals vanish on forms exact at $`\eta=0`$, so by the
              collapse (Proposition S) $`D_\Sigma=\kappa D_{\mathcal T}`$ on
              $`z^{p+1}w`$.
            - On $`v_{p-1}`$ and $`v_p`$: $`v_q`$ and $`z^{p+1}w`$ are
              $`g`$-invariant, so
              $`D_{\mathcal T}(v_q)/D_{\mathcal T}(z^{p+1}w)=A(v_q)/A(z^{p+1}w)=R_T(q)`$,
              with $`A`$ as in part 8. Part 8's closed forms give
              $`R_T(q)=R_\Sigma(q)=D_\Sigma(v_q)/D_\Sigma(z^{p+1}w)`$. Hence
              $`D_\Sigma=\kappa D_{\mathcal T}`$ on $`v_q`$.
            - On $`\Phi_0`$: $`D_\Sigma(\Phi_0)=0`$ by the pole bound, and the
              tori give 0 (part 10).
            - On $`\tau_1`$, $`\tau_2`$: $`x\in\Lambda`$, so
              $`\langle x,\tau_a\rangle=0`$ identically (proof of 1).
          - So $`x(0)`$ pairs to zero with a basis of $`H^4(0)`$. Hence
            $`x(0)=0`$, $`x\in\eta\Lambda`$ by injectivity, and
            $`X\in\eta^{-1}\Lambda`$. Theorem C's step 4 also goes through
            verbatim with $`\gamma_{\rm near}(0)=S_{\rm near}`$ and
            $`\gamma_{\rm far}(0)=S_{\rm far}`$, since it uses only their
            periods: nothing in Theorem C's proof uses the families beyond
            (T)'s two clauses.
          - The equivalent form. By part 6 and the minimal-order argument of
            step 2 applied to $`[\Sigma]`$ alone, $`\eta^2[\Sigma]`$ lies in
            $`\Lambda`$, and $`D_\Sigma(F)=\langle(\eta^2[\Sigma])(0),F\rangle`$.
            $`\eta^2\mathcal T`$ lies in $`\Lambda`$ (3), with
            $`(\eta^2\mathcal T)(0)=(S_{\rm near}+S_{\rm far}/2)/(2\pi i)^2`$.
            So $`x(0)=(\eta^2[\Sigma])(0)-\kappa(\eta^2\mathcal T)(0)`$, and
            $`X\in\eta^{-1}\Lambda`$ iff $`x(0)=0`$ in $`H_4(0)`$.
          - $`\kappa`$ is defined: $`D_{\mathcal T}(z^pw)\ne0`$, because the
            six tori give $`z^qw`$ the same period, $`M[z^q]`$ times one
            nonzero constant, and $`M[z^p]\ne0`$ for $`p\notin\mathbb Z`$. The
            tori are normalised as in Theorem C's (T2): each near torus as the
            value at $`\eta=0`$ of the Baikov tube of item 2 of *The Baikov
            frame*, with period $`(2\pi i)^3M[F]`$ on $`F(z)\,w`$, and each far
            pair with $`2(2\pi i)^3M[F]`$. This comes from the compact tori
            only, not from the tails, so $`\kappa=1`$ in the normalisation of
            section 6 for the same reason as in Theorem C (Theorem G). Another
            normalisation of the tori multiplies $`\kappa`$ by the inverse
            factor and leaves the class identity unchanged. $`\blacksquare`$

       *What it changes.*
       - (T) named the families $`T_c=(e^{2\pi i\eta}-1)^2\tilde A_c`$ at a
         near end (with the far-end factor at a far end). At the near ends
         they are not twisted chains in $`U_B`$ for the full integrand (run
         37, below): on the tails $`\tau_\beta`$ and $`\tau_y`$ of Theorem T
         the far propagator $`z_4=x_{04}^2`$ vanishes on a real
         2-dimensional set. GATE_6_GLOBAL records this for the model's
         product chain ("First constraint: the attachment cannot be global
         in $`y`$"). So (T) as stated is not well posed at the near ends, and
         item 2 of *The Baikov frame* is amended accordingly. The far-end
         chains of Proposition T″ were not checked. Whether some other
         family of locally finite cycles realises the tube with the torus
         as its value is not addressed; Proposition T\* does not need one.
       - Scope: the points where $`\dim H^4(0)=5`$ (part 16, "Extension in
         $`p`$" and "What it gives"): $`p=\pm\tfrac14,\pm\tfrac13`$ and
         all but finitely many $`p`$ modulo 1, at every $`t/s`$ (part 18). Spacelike diagonals only.
         Where $`\dim H^4(0)>5`$ the common kernel of $`\tau_1,\tau_2`$ is
         larger than the image and the argument does not apply.
       - Not addressed, as before: $`R`$ as chains (section 6), and the
         timelike case.

       *Checks* (run 37, criteria fixed before each step).
       - *Regularisation* (the remark after Theorem C on non-resonance).
         On a log resolution of $`(\mathbb P^4,\bar G+\sum Z_i+H_\infty)`$
         every boundary divisor has a non-integral exponent for
         $`0<|\eta|<\varepsilon`$. The non-normal-crossing locus is the four
         edge lines with their points at infinity, the four corners, and the
         vertex $`P`$ of the cone at infinity. Near the edges the resolution
         can be taken functorial, so a product with the line of $`Z_0`$, and
         $`H_\infty`$ enters no exceptional divisor there. At $`P`$,
         $`G_1(P)=-st(s+t)/4\ne0`$ and $`\operatorname{rank}G_2=3`$, and two
         blow-ups give exceptional divisors with $`\eta`$-coefficients $`-1`$
         and $`-2`$. Exact; reviewed internally (review 29, with corrections:
         the functorial resolution near the edges, and the count of
         resonant divisors on the resolution, not on $`\mathbb P^4`$).
       - *Where the near-end tails end* (exact, symbolic in $`T`$). As
         $`y\to\infty`$ the chain tends to the cone at infinity, and to $`P`$
         only where $`x=-\beta/(1-\beta)`$, which on the chain is the single
         point $`(\beta,x)=(\tfrac12,-1)`$ of $`\tau_\beta\times\tau_y`$. As
         $`\beta\to1`$ it tends to $`\{z_3=0\}\cap\bar G`$, away from the edges
         and corners. No end point lies on an edge line, a corner or an edge
         point at infinity.
       - *The test that failed.* The registered prediction was that
         $`\tilde A_c`$ avoids $`z_4=0`$ at finite points. A 30-digit scan at
         $`T=3`$ and $`2`$ and radii $`R=0.1`$ and $`0.2`$, with $`y`$ up to
         $`10^6`$, found zeros on every tail piece: 311 to 2 268 grid lines per
         piece and case, 12 555 in all. There were none on the compact piece
         $`S_R\times S_R\times\ell`$, as Proposition T′ implies. On
         $`\tau_\beta\times\tau_y`$ the zeros lie at $`x=-1`$, on the surface of
         GATE_6_GLOBAL's "First constraint"; an exact example is $`T=3`$,
         $`\beta=\tfrac12`$, $`x=-1`$, $`y=3`$, $`t=\sqrt2/4`$ on the transverse
         segment. The prediction for the zeros covered only
         $`\tau_\beta\times\tau_y`$; the other tail pieces were found by the
         registered scan.
       - Reviewed internally (review 30), with corrections: the citation of
         the remark; the normalisation behind $`\kappa`$; why
         $`\eta^2[\Sigma]\in\Lambda`$; the chain from the anchor to $`v_q`$;
         the amendment of item 2; the branch and orientation of $`gX`$; and
         item 2 of the proof by antisymmetry, without run 17. The review's own
         checks:
         - Proposition J on $`U_B`$, exact for symbolic $`\eta`$ and $`p`$ at
           $`T=1/3`$ and $`1/8`$: the scaling generators are polynomial vector
           fields of degree 2 in Baikov coordinates, and
           $`\nabla_\eta\xi_a=2\eta c_a\tau_a`$;
         - $`g`$, exactly: proper, orthochronous, fixes $`\nu`$;
           $`g^*z_i=z_{i+2}`$, $`g^*G=G`$, $`g^*\sigma_a=-\sigma_a`$;
         - the tori of the second edge piece, rebuilt from scratch by the
           repository's torus routines on the relabelled square: their
           $`z^{p+1}w`$ periods equal those of the first piece to
           $`10^{-12}`$, $`\sigma`$ is opposite, and $`N+gN`$ pairs with
           $`\tau_a`$ below $`1.1\times10^{-12}`$;
         - zeros of $`z_4`$ on the literal near-end chain, exact on
           $`\tau_\beta\times\tau_y`$ and refined to $`10^{-31}`$ on
           $`S_R\times\tau_y`$.
       - The test file `test_tube_families.py` checks the exact zero and the
         action of $`g`$ on $`G`$ and $`\sigma_a`$.

14. *The half-integers: concentration for $`\eta\in\tfrac12+\mathbb Z`$.*
    Proposition K needs the monodromy $`e^{-4\pi i\eta}`$ at infinity to
    differ from 1, which fails at the half-integers. There the twist of $`G`$
    is trivial instead, and that gives a different proof.

    **Proposition K′.** For every $`p\notin\mathbb Z`$ and every
    $`\eta\in\tfrac12+\mathbb Z`$, with $`st(s+t)\ne0`$, the twisted cohomology
    of $`U_B`$ is concentrated in degree 4, and $`\dim H^4=3`$.

    *Corollary.* For $`p\notin\mathbb Z`$, $`\dim H^4=3`$ and $`H^3=0`$ for every
    $`\eta\notin\mathbb Z`$ (Propositions K and K′). At every integer, in part
    13's scope (both diagonals spacelike), $`H^3\ne0`$ (Proposition J) and
    $`\dim H^4\ge5`$ (Lemma L), by the periodicity of part 11. So, there, the
    cohomology jumps exactly at the integers.

    *Proof.* By Deligne's comparison theorem it is enough to work with the
    local system $`L`$ of $`u`$. As in part 11, the flat sections have the
    inverse monodromies, and every condition used below is invariant under
    inversion. At $`\eta\in\tfrac12+\mathbb Z`$,
    $`\lambda_G=e^{2\pi i(\eta-1/2)}=1`$. So $`L`$ is the restriction to $`U_B`$
    of the rank-one local system $`L_z`$ on the torus
    $`T=(\mathbb C^*)^4`$ with monodromy $`e^{2\pi i\beta_i}`$ about
    $`z_i=0`$.

    1. *Gysin.* $`Q=\{G=0\}\cap T`$ is a smooth hypersurface of $`T`$, since
       $`\bar G`$ is smooth (part 11). The residue sequence
       $`\cdots\to H^k(T,L_z)\to H^k(U_B,L)\to H^{k-1}(Q,L_z)\to H^{k+1}(T,L_z)\to\cdots`$
       and $`H^*(T,L_z)=0`$ (Künneth; $`e^{2\pi i\beta_1}=e^{-2\pi ip}\ne1`$)
       give $`H^k(U_B,L)\cong H^{k-1}(Q,L_z)`$. It remains to show that
       $`H^*(Q,L_z)`$ is concentrated in degree 3, with dimension 3.
    2. *Moving infinity.* $`\sum\beta_i=-4`$, so in projective coordinates
       $`\prod z_i^{\beta_i}=Z_0^4\prod Z_i^{\beta_i}`$, and $`L_z`$ is
       unramified along the hyperplane at infinity $`H`$.
       - So $`L_z`$ extends to $`Y=\bar G\setminus(D_1\cup\dots\cup D_4)`$,
         with $`D_i=\bar G\cap\{Z_i=0\}`$. $`Y`$ is smooth and of dimension 3.
         It is affine, being closed in the affine
         $`\{Z_1Z_2Z_3Z_4\ne0\}\subset\mathbb P^4`$.
       - $`Q=Y\setminus H_Y`$, with $`H_Y=(\bar G\cap H)\setminus\bigcup D_i`$.
    3. *$`Y`$ is acyclic.* Let $`\iota:Y\to\bar G`$ be the inclusion. The stalks
       of $`R\iota_*L_z`$ vanish at every point of $`D=\bigcup D_i`$:
       - *Smooth points of one $`D_i`$*: a punctured disc times a polydisc,
         with monodromy $`e^{2\pi i\beta_i}\ne1`$.
       - *Normal crossings*: Künneth, with a nontrivial factor. These are the
         points of $`D_1\cap D_3`$ and $`D_2\cap D_4`$ other than the corners,
         including those at infinity.
         - The conics $`\bar G\cap\{Z_1=Z_3=0\}`$ and
           $`\bar G\cap\{Z_2=Z_4=0\}`$ are smooth (run 26, E3).
         - Each $`D_i`$ has rank 3 (E4), so it has one singular point. By E1
           (the tangent hyperplane there is $`z_i=0`$) that point is the
           corner with middle index $`i`$.
       - *The adjacent edges.* On $`\{z_i=z_{i+1}=0\}`$, $`G`$ is the square
         of an affine function $`\lambda`$, so
         $`G=\lambda^2+z_iA+z_{i+1}B`$ with $`A`$, $`B`$ affine. On the edge
         line $`z_i=z_{i+1}=\lambda=0`$, $`A`$ and $`B`$ vanish only at the two
         corners on it (E2), and at its point at infinity they do not vanish
         (part 11).
         - Elsewhere on it, $`(v,\lambda,y)`$, with $`v=z_iA`$ and $`y`$ any
           coordinate along the edge, are coordinates on $`\bar G`$. In them
           the pair is $`\{v=0\}\cup\{v+\lambda^2=0\}`$ times a disc: two
           smooth surfaces with a simple tangency.
         - The complement of the tacnode $`v(v+\lambda^2)=0`$ in a small ball
           retracts onto the complement of its link, the torus link
           $`T(2,4)`$, which is aspherical, with fundamental group
           $`\langle g_1,g_2\mid(g_1g_2)^2=(g_2g_1)^2\rangle`$. Here $`g_1,g_2`$ are
           the meridians of the two branches, oriented as complex curves.
         - The presentation complex of this group is aspherical too (one
           relator, not a proper power; Lyndon), so it computes the cohomology
           with local coefficients.
         - For monodromies $`\mu,\nu`$ about the two branches the twisted
           cochain complex is $`\mathbb C\to\mathbb C^2\to\mathbb C`$, with
           $`d^0=(\mu-1,\nu-1)`$ and $`d^1=(1+\mu\nu)\,(1-\nu,\;\mu-1)`$ (Fox
           calculus). It is acyclic iff $`(\mu,\nu)\ne(1,1)`$ and
           $`\mu\nu\ne-1`$.
         - With one meridian reversed (the mirror presentation) the condition
           would read $`\mu\nu^{-1}\ne-1`$, so the orientation matters.
           Review 20 confirmed the complex one independently.
         - Here $`\mu\nu=e^{2\pi i(\beta_i+\beta_{i+1})}=e^{-4\pi i}=1`$.
       - *The corners.* At the corner $`z_a=z_b=z_c=0`$ ($`b`$ the middle
         index), $`\partial G/\partial z_b\ne0`$ and the other partials vanish
         (E1).
         - So $`(z_a,z_c,w)`$, with $`w`$ the fourth coordinate minus its
           value at the corner, are coordinates on $`\bar G`$ there.
         - Since $`G|_{z_b=0}=Q_c(z_a,z_c,w)`$ is a homogeneous quadratic form
           of rank 3 (E1), the implicit function theorem gives
           $`z_b=\text{unit}\cdot Q_c`$ on $`\bar G`$ near the corner.
         - So $`D_a`$ and $`D_c`$ are coordinate planes, and $`D_b`$ is exactly
           the cone $`Q_c=0`$. $`Q_c`$ has rank 1 on each plane, so each plane is
           tangent to the cone along an edge; and $`Q_c(0,0,1)\ne0`$ (E1).
         - The configuration is invariant under scaling. A ball about the
           corner minus $`D`$ retracts onto the complement in $`\mathbb C^3`$,
           a $`\mathbb C^*`$-bundle over $`\mathbb P^2\setminus C`$, where $`C`$
           consists of two lines and a conic tangent to both.
         - The orbit circle winds once about $`D_a`$ and $`D_c`$ and twice
           about $`D_b`$, so its monodromy is
           $`e^{2\pi i(\beta_a+\beta_c+2\beta_b)}=e^{-8\pi i}=1`$.
         - The bundle is trivial over $`\mathbb P^2\setminus C`$, which lies in
           $`\{z_a\ne0\}\cong\mathbb C^2`$. Since the orbit monodromy is 1,
           $`L_z`$ is pulled back from it. So the stalk is
           $`H^*(\mathbb P^2\setminus C,L')\otimes H^*(\mathbb C^*)`$.
         - In the chart $`z_a=1`$, with $`x=z_c`$ and $`y=w`$,
           $`\mathbb P^2\setminus C=\{x\ne0,\ Q_c(1,x,y)\ne0\}`$.
         - $`Q_c(1,x,y)=A\,(y-y_c(x))^2-kx`$, with $`A=Q_c(0,0,1)\ne0`$,
           $`y_c`$ affine and $`k\ne0`$ (E1: the discriminant in $`y`$ is a
           nonzero multiple of $`x`$). In the 16$`G`$ normalisation,
           $`(A,k)=(t^2,4s(s+t))`$ for the middle indices 1, 3 and
           $`(s^2,4t(s+t))`$ for 2, 4.
         - In the coordinates $`(x,\,y-y_c(x))`$, $`\mathbb P^2\setminus C`$ is
           therefore the complement of a line and a parabola with a simple
           tangency. That curve is weighted homogeneous, so the complement
           retracts onto the complement of a tacnode's link.
         - The monodromies are $`\mu=e^{2\pi i\beta_c}`$ about the line and
           $`\nu=e^{2\pi i\beta_b}`$ about the parabola. So
           $`\mu\nu=e^{2\pi i(\beta_b+\beta_c)}=e^{-4\pi i}=1`$, and
           $`H^*(\mathbb P^2\setminus C,L')=0`$ by the tacnode computation.
         - Equivalently, project to $`x`$: the fibre is $`\mathbb C`$ minus
           two points, which are exchanged about $`x=0`$, and $`H^1`$ of the
           fibre is one-dimensional. By homogeneity its period is proportional
           to $`x^{\beta_b+\beta_c+1/2}`$, so its monodromy is
           $`-e^{2\pi i(\beta_b+\beta_c)}=-1`$.
       - No other points: the triple intersections are the four corners,
         the quadruple one is empty, and none of these is at infinity (part 11:
         the coordinate points are not on $`\bar G`$).
       - So $`H^*(Y,L_z)=H^*_c(Y,L_z)`$. Artin's vanishing theorem, both ways as
         in part 11, concentrates it in degree 3. Its dimension is
         $`-\chi(Y)=0`$ (E5: $`\chi(\bar G)=4`$ and $`\chi(D)=4`$). So
         $`H^*(Y,L_z)=0`$.
    4. *The cone at infinity.* $`\bar G\cap H=\{G_2=0\}`$ is the cone of rank 3
       with vertex $`P`$ (part 11). $`H_Y=Y\cap H`$ is affine, of dimension 2,
       and smooth except at $`P`$, where it has an $`A_1`$ point. It is a
       Cartier divisor in the smooth $`Y`$, hence a local complete
       intersection, so $`L_z[2]`$ is perverse on it.
       - The boundary is the four conics $`\{G_2=0,\ Z_i=0\}`$, which are
         smooth and miss $`P`$ (part 11). Opposite ones meet in two simple
         points. Adjacent ones meet only at $`h_{i,i+1}`$, where part 11's
         coordinates give the tacnode $`\{v'=0\}\cup\{v'+\lambda^2=0\}`$ on
         the cone. No three meet.
       - The stalks vanish as in step 3 ($`\mu\nu=1`$ at the tacnodes). So
         $`H^*(H_Y,L_z)`$ is concentrated in degree 2, with dimension
         $`\chi(H_Y)=3`$ (E5: $`\chi=3`$ for the cone and 0 for the union of the
         conics).
    5. *Assembling.* $`L_z`$ is unramified near $`H_Y`$.
       - The local cohomology sheaf $`\mathcal H^j_{H_Y}(L_z)`$ is
         $`L_z|_{H_Y}`$ for $`j=2`$ and 0 otherwise. At smooth points this is
         purity.
       - At $`P`$, $`H_Y=\{f=0\}`$ with $`f=x_1^2+x_2^2+x_3^2`$ in coordinates
         on $`\bar G`$ (part 11). Its Milnor fibre is a 2-sphere with monodromy
         $`-1`$ on $`H^2`$, so the complement in a ball has the cohomology of
         $`\mathbb C^*`$, and the stalk of $`\mathcal H^2`$ is one-dimensional.
         It is generated by the class of $`d\log f`$, which restricts to the
         generator at nearby points. So the sheaf is $`L_z|_{H_Y}`$ there too.
         (Equivalently: an $`A_1`$ point is $`\mathbb C^2/\pm1`$, a rational
         homology manifold, where purity holds.)
       - The sequence of the pair then reads
         $`\cdots\to H^{k-2}(H_Y,L_z)\to H^k(Y,L_z)\to H^k(Q,L_z)\to H^{k-1}(H_Y,L_z)\to\cdots`$.
         With step 3, $`H^k(Q,L_z)\cong H^{k-1}(H_Y,L_z)`$: concentrated in degree
         3, with dimension 3.
       - With step 1, $`H^k(U_B,L)\cong H^{k-2}(H_Y,L_z)`$, which is
         concentrated in degree 4, with dimension 3. $`\blacksquare`$

    *Remarks.*
    - *The classes come from infinity.* At $`\eta\in\tfrac12+\mathbb Z`$ the
      composite of the residue along $`G=0`$ and the residue along the
      hyperplane at infinity, $`H^4(U_B)\to H^2(H_Y)`$, is an isomorphism.
      - A form $`z^nG^m\,d^4z`$ with $`m+\eta-\tfrac12\ge0`$ extends to the
        torus with its twist: multiply by $`G^{\eta-1/2}`$. So it is exact,
        since $`H^4(T,L_z)=0`$.
      - The window's unknowns have $`m=0`$ and $`m=-1`$. (Part 11 calls the
        levels of its relations 0 and 1.) So the forms with $`m=0`$ are exact
        at $`\eta=\tfrac12`$, and those with $`m=0`$ and $`m=-1`$ are exact at
        $`\eta=\tfrac32`$.
      - In part 11's exploratory window spans (0 at $`\eta=\tfrac12`$, 3 at
        $`\eta=\tfrac32`$), the true span is therefore 0 at both. The 3 is
        the window's, as part 11 records, and the failed prediction stays
        recorded.
    - *$`p\in\mathbb Z`$.* Then $`L`$ is trivial at $`\eta\in\tfrac12+\mathbb Z`$, and
      $`H^0\ne0`$. The condition cannot be dropped, whereas Proposition K
      needs none on $`p`$.
    - *Why not at $`\eta=0`$.* Step 1 needs the twist of $`G`$ to be trivial;
      at the integers it is $`-1`$.
      - The corners are resonant at both. In $`\mathbb C^4`$, the weighted
        blow-up of a corner (weights 1, 1, 1, 2 on $`z_a,z_c,w,z_b`$, so that
        $`G`$ has order 2) has exceptional divisor with monodromy
        $`e^{2\pi i(\beta_a+\beta_c+2\beta_b+2\eta-1)}=e^{4\pi i\eta}`$.
      - At the half-integers, the stalks of step 3 at the corners (on
        $`\bar G`$, a different space) vanish only because the two points of
        the fibre are exchanged, which gives the $`-1`$.
    - *What it settles.* For $`p\notin\mathbb Z`$, the dimension is 3 at every
      non-integer $`\eta`$.
      - At a half-integer $`\eta_0`$, $`H_3(U_B,L_{\eta_0})=0`$ by K′ and
        duality. So the localised $`H_3`$ of part 13's complex vanishes
        (Nakayama), and $`\Lambda/(\eta-\eta_0)\Lambda\to H_4(\eta_0)`$ is an
        isomorphism.
      - So every compact cycle at $`\eta_0`$ is the value of a holomorphic
        family. This does not need part 13's spacelike hypothesis.
    - *What it does not settle.* The dimension at the integers: at least 5
      in part 13's scope, and at most 20 (part 15); exactly 5 at three
      points, at two values of $`t/s`$ (part 16).

    *Checks* (run 26, criteria fixed before it; `half_integer_data`,
    `character_sum`, `reciprocal_l_function`, `l_function_weights`).
    - *E, the exact data* (symbolic $`s,t`$; every determinant a nonzero
      constant times powers of $`s`$, $`t`$ and $`s+t`$). All hold:
      - E1: at each corner, $`\partial G/\partial z_b=-st(s+t)/4`$ and the
        other partials vanish. $`Q_c`$ is homogeneous of rank 3 (determinant
        $`-s^2t^2(s+t)^2/1024`$), of rank 1 on both planes, with
        $`Q_c(0,0,1)=s^2/16`$ or $`t^2/16`$, and discriminants
        $`s^2t(s+t)x/16`$ or $`st^2(s+t)x/16`$;
      - E2: on each edge, $`\partial G/\partial z_i`$ and
        $`\partial G/\partial z_{i+1}`$ vanish exactly at the expected corners;
      - E3, E4: the opposite conics and the four $`D_i`$ have rank 3;
      - E5: $`\chi(Y)=0`$, $`\chi(H_Y)=3`$, and $`\chi(Q)=-3=-\chi(U_B)`$.
    - *F, the tests that could fail: finite fields.* By the
      Grothendieck–Lefschetz trace formula, the sum of a Kummer character
      over the $`\mathbb F_{\ell^r}`$-points is the alternating trace of
      Frobenius on $`H^*_c`$. (Here $`\ell`$ is the characteristic, not the
      prime of the $`\ell`$-adic coefficients.)
      - The characters: $`\psi^{\mp a}`$ on $`z_1,z_3`$ and $`\psi^{\pm a}`$ on
        $`z_2,z_4`$ ($`p=a/N`$, with $`\psi`$ of order $`N\mid\ell-1`$), and the
        trivial character on $`G`$. The sums are exact in
        $`\mathbb Z[\zeta_N]`$.
      - What the proposition predicts, given good reduction:
        - $`H^*_c(Y)=0`$;
        - $`H^*_c(H_Y)`$ is concentrated in degree 2, with dimension 3. It is
          pure of weight 2: $`L_z[2]`$ is the intersection complex of $`H_Y`$
          ($`P`$ is rationally smooth), and $`H^2_c=H^2`$ because the boundary
          stalks vanish;
        - $`H^4_c(U_B)\cong H^2_c(H_Y)`$.
      - F1: the sum over $`Y`$ vanishes. It does, exactly, in all 137 cases
        at $`r=1`$ (every odd $`\ell\le61`$ and every $`N\in\{2,3,4,5,6,8\}`$
        dividing $`\ell-1`$, two exponents and two $`(s,t)`$) and in all 25 at
        $`r\ge2`$, up to $`\mathbb F_{3^6}`$ and $`\mathbb F_{5^4}`$.
      - F2: the reciprocal $`L`$-function of $`H_Y`$ is a cubic whose
        reciprocal roots have absolute value $`\ell`$.
        - It is, at all seven points: $`\ell=3,5,7,13`$ and $`N=2,3,4,6,12`$,
          computed to $`T^8`$ at $`\ell=3`$, $`T^6`$ at $`\ell=5`$, $`T^5`$ at
          $`\ell=7`$ and $`T^3`$ at $`\ell=13`$.
        - For example, $`1-T+3T^2-27T^3=(1-3T)(1+2T+9T^2)`$ at $`\ell=3`$, and
          $`1-T-5T^2+125T^3=(1+5T)(1-6T+25T^2)`$ at $`\ell=5`$, $`N=2`$.
      - F3 (consistency: an identity given F1, so it checks the code): the
        sum over $`U_B`$, by brute force, equals that over $`H_Y`$, in all 14
        cases.
      - F4 (control in Proposition K's range, which tests the method): a
        character of order 4 on $`G`$ ($`\eta\equiv\tfrac14,\tfrac34`$) at
        $`\ell=5`$.
        - Computed to $`T^4`$: the reciprocal $`L`$-function of $`U_B`$ has
          zero $`T^4`$ coefficient and nonzero $`T^3`$, in all four cases.
        - Recorded, not predicted: its reciprocal roots have absolute value
          $`\ell^2`$ (weight 4), against $`\ell`$ at the half-integers.
      - F5 (exploratory, at $`\eta=0`$, with the character on $`G`$
        quadratic): the reciprocal $`L`$-function of $`U_B`$ is not a cubic.
        - Its coefficients are nonzero up to $`T^6`$ at $`\ell=3`$ and up to
          $`T^4`$ at $`\ell=5`$, as far as computed. That is incompatible with
          a three-dimensional $`H^4_c`$ alone.
        - So the test sees the known jump at $`\eta=0`$, which makes F1 and
          F2 more telling.
        - The first run of F5 was cut off when a session ended; it was rerun
          unchanged.
      - F6 (controls):
        - with trivial characters, the sum over $`Y`$ is its point count (64
          at $`\ell=5`$);
        - with the resonant exponents $`(1,1,1,1)/4`$ (corners and edges
          resonant, $`\mu\nu=-1`$), the sum over $`Y`$ is $`32-16i`$,
          $`-1728+2304i`$ and $`30752-169136i`$ for $`r=1,2,3`$, and the
          reciprocal $`L`$-function of $`H_Y`$ is not a cubic (nonzero to
          $`T^6`$).
        - So F1 and F2 can fail.
      - Good reduction:
        - The exact data persist for every odd $`\ell`$ with
          $`st(s+t)\not\equiv0`$: the determinants are powers of 2 times
          powers of $`s`$, $`t`$ and $`s+t`$.
        - What is assumed is that the tame local analysis of steps 3 to 5
          holds in characteristic $`\ell`$. So F is evidence, not proof.
        - It is independent of the local analysis.
        - At the integers, part 17 proves good reduction for part 15's
          double cover (Proposition GR). The half-integers are not covered
          there, so here it remains an assumption.
    - The test runs the exact data, F1 at five points, F2 at
      $`\ell=3`$ ($`R=6`$), F3 for $`r\le2`$, and the resonant control.
    - Reviewed internally (review 20), with corrections:
      - why the local cohomology sheaf at $`P`$ is $`L_z|_{H_Y}`$ (the
        generator $`d\log f`$);
      - the orientation of the meridians at the tacnodes;
      - the scope of the Corollary at the integers;
      - why $`Y`$ is affine (it is not a hyperplane section that is
        removed);
      - the inverse monodromies;
      - the corner reduced to the tacnode, by completing the square;
      - the levels, the purity statement, what good reduction assumes, and
        notation.
    - The review found no error. Its own checks, with criteria fixed before
      them and its own code (only `baikov_gram` imported):
      - the exact data again, with every boundary stratum classified (15 in
        $`\mathbb P^4`$ and 15 at infinity): none is missed;
      - the corner fibre period continued numerically: monodromy $`-1`$ in
        8 of 8 cases, to $`3.4\times10^{-10}`$, with controls giving $`+1`$ and
        $`-e^{2\pi i(-0.24)}`$ as predicted. Twisted integration by parts
        gives the exponent $`\beta_b+\beta_c+\tfrac12`$ exactly at all four
        corners;
      - the sum over $`Y`$ is zero in 321 cases at $`r=1`$ (12 new primes,
        67 to 113, and three new $`(s,t)`$). Of these, 78 use general
        non-resonant exponents, a class run 26 did not try (every
        $`e_i\not\equiv0`$, $`e_i+e_{i+1}\not\equiv N/2`$), for which the same
        local analysis applies;
      - the sum over $`Y`$ is zero in 11 cases with $`r\ge2`$;
      - the reciprocal $`L`$-function of $`H_Y`$ is a cubic with all
        reciprocal roots of absolute value $`\ell`$ (in every embedding) at
        six points, four of them with general exponents;
      - the sum over $`U_B`$, by another route, equals that over $`H_Y`$ in 5
        cases;
      - with trivial characters, in 46 cases ($`3\le\ell\le43`$),
        $`\#Y=(\ell-1)^3`$, $`\#H_Y=\ell^2-3\ell+3+e_{13}+e_{24}`$, and
        $`\#U_B`$ fits part 11's formula. At $`\ell=1`$ these give 0, 3, 3:
        evidence for the Euler characteristics, not proof.
    - One of the review's criteria failed. It required the Fox complex from
      two presentations of the tacnode group to agree. They disagree at 6
      of 40 points, because one presentation is the mirror image. The
      criterion was mis-specified, and the failure stays recorded. It led
      to the orientation correction above.
    - Two of the review's listed cases were not valid and were dropped, by
      its own error:
      - one exponent vector that was resonant (skipped by its pre-check);
      - one control at $`s+t\equiv0`$.
    - Its other resonant controls gave zero. Only their edges were
      resonant, not their corners, so they were weak controls; run 26's F6
      remains the meaningful one.

15. *The integers: an upper bound at $`\eta=0`$, and the structure the finite fields show.*
    At $`\eta\in\mathbb Z`$ the twist of $`G`$ is $`-1`$. A double cover removes it.

    **Proposition M.** For $`p\notin\mathbb Z`$, $`\eta\in\mathbb Z`$ and $`st(s+t)\ne0`$:
    $`H^0=H^1=0`$, $`\dim H^2\le1`$, $`\dim H^3\le17`$, and so
    $`5\le\dim H^4\le20`$ (the lower bound in part 13's scope, Lemma L).

    *Proof.* By periodicity take $`\eta=0`$; then $`L=L_z\otimes L_G`$ with
    monodromy $`-1`$ about $`G=0`$.
    1. *The double cover.* Let $`X=\{w^2=16G(z)\}\subset\mathbb C\times T`$,
       with $`\pi(w,z)=z`$. It is smooth (part 11: $`Q`$ is smooth) and
       affine. $`\pi_*\mathbb C=\mathbb C\oplus j_!L_G`$, with
       $`j:T\setminus Q\to T`$, and $`j_!L_G=Rj_*L_G`$ because the
       monodromy about the smooth $`Q`$ is $`-1`$. Since $`\pi`$ is finite,
       the projection formula gives
       $`H^*(X,\pi^*L_z)=H^*(T,L_z\otimes\pi_*\mathbb C)=H^*(T,L_z)\oplus H^*(U_B,L)`$,
       and $`H^*(T,L_z)=0`$. So $`H^*(X,\pi^*L_z)\cong H^*(U_B,L)`$; below,
       $`L_z`$ means $`\pi^*L_z`$.
    2. *The compactification.* $`\bar X=\{w^2=16\bar G(Z)\}\subset\mathbb P^5`$
       is a smooth quadric (E1), and $`X=\bar X\setminus(E_0\cup\dots\cup E_4)`$,
       with $`E_i=\bar X\cap\{Z_i=0\}`$. $`L_z`$ has monodromy
       $`e^{2\pi i\beta_i}\ne1`$ about $`E_i`$ for $`i\ge1`$, and none about
       $`E_0`$ ($`\sum\beta_i=-4`$).
       - Let $`x\in\bar X`$ and $`I=I(x)=\{i:Z_i(x)=0\}`$. The tangent
         hyperplane of $`\bar X`$ at $`x`$ is given by the bilinear form, so
         the $`E_i`$, $`i\in I`$, meet transversally at $`x`$ unless
         $`x=(w=0,v)`$ with $`v`$ in the kernel of the form restricted to
         $`\{Z_I=0\}`$.
       - By E7 the kernels, over all 31 sets $`I`$, give only: the vertex
         $`\tilde P`$ (at infinity), the four corners (each from both
         $`I=\{b\}`$ and $`I=\{a,b,c\}`$), the four adjacent edge lines, and
         their points at infinity $`\tilde h_{i,i+1}`$.
       - So the boundary has normal crossings everywhere else.
    3. *The local models* (all exact).
       - *Edges.* Near the edge line, $`16\bar G=\lambda^2+Z_iA+Z_{i+1}B`$ with
         $`A,B`$ units (parts 11 and 14), so on $`\bar X`$ there are
         coordinates $`(u,a,b,y)`$, with $`u=Z_iA`$ and $`a,b=w\mp\lambda`$, in
         which $`E_i=\{u=0\}`$ and $`E_{i+1}=\{u=ab\}`$. At $`\tilde h_{i,i+1}`$
         one may take $`y=Z_0`$, so $`E_0=\{y=0\}`$ is a further transversal
         coordinate hyperplane.
       - *Corners.* $`\partial G/\partial z_b\ne0`$ and $`G|_{z_b=0}=Q_c`$, so
         $`z_b=\text{unit}\cdot(w^2-Q_c(z_a,z_c,y))`$ on $`\bar X`$. By E4,
         $`Q_c=AY^2-kz_az_c`$ with $`Y`$ linear and $`Ak\ne0`$. So in the
         coordinates $`(z_a,z_c,a,b)`$, with $`a,b=\sqrt AY\mp w`$, the three
         divisors are $`z_a=0`$, $`z_c=0`$ and $`kz_az_c=ab`$.
       - *The vertex.* $`\tilde P=(w=0,Z=P)`$ lies on no $`E_i`$ with $`i\ge1`$,
         and $`Z_0|_{\bar X}`$ has a nondegenerate critical point there (E3):
         $`E_0`$ has an ordinary double point.
    4. *The boundary stalks* of $`R\iota_*L_z`$, $`\iota:X\to\bar X`$.
       - Normal crossings with some $`E_i`$, $`i\ge1`$: $`0`$ (Künneth).
       - $`E_0`$ alone: $`\mathbb C\oplus\mathbb C[-1]`$.
       - $`\tilde P`$: the complement of $`\{x_1^2+\dots+x_4^2=0\}`$ in a ball
         fibres over $`\mathbb C^*`$ with fibre $`\simeq S^3`$ and trivial
         monodromy on $`H^3`$, so $`\mathbb C\oplus\mathbb C[-1]\oplus\mathbb C[-3]\oplus\mathbb C[-4]`$.
       - *Edges.* $`\Omega_e=\{u\ne0,\ u\ne ab\}\cong\mathbb C^*_u\times F'`$ by
         $`a'=a/u`$, with $`F'=\{a'b\ne1\}\subset\mathbb C^2`$, and
         $`L=u^{\beta_i+\beta_{i+1}}(1-a'b)^{\beta_{i+1}}`$, trivial along
         $`u`$ since $`\beta_i+\beta_{i+1}=-2`$.
         - $`F'\cap\{a'\ne0\}\cong\mathbb C^*\times(\mathbb C\setminus\{1\})`$
           (by $`c=a'b`$) is acyclic for $`L`$, so the Gysin sequence of the
           divisor $`\{a'=0\}\cong\mathbb C`$ gives $`H^*(F',L)=\mathbb C[-2]`$.
         - So the stalk on the open edge is $`\mathbb C[-2]\oplus\mathbb C[-3]`$,
           and at $`\tilde h`$ it is that times $`H^*(\mathbb C^*)`$.
       - *Corners.* The configuration is homogeneous, and
         $`\Omega_c\cong\mathbb C^*_{z_c}\times\Omega_e`$ by $`u=z_az_c`$, with $`L`$
         trivial along $`z_c`$ ($`\beta_a=\beta_c`$). So the stalk is
         $`\mathbb C[-2]\oplus\mathbb C^2[-3]\oplus\mathbb C[-4]`$, and its
         degree-2 class restricts to the generator on both adjacent edges.
    5. *The bound.* Let $`K=R\iota_*L_z|_\partial`$. The triangle
       $`\iota_!L_z\to R\iota_*L_z\to K`$ gives
       $`H^k_c(X)\to H^k(X)\to H^k(\partial,K)\to H^{k+1}_c(X)`$, and
       $`H^k_c(X)=0`$ for $`k<4`$ (Artin; $`X`$ is affine). So
       $`\dim H^k(X)\le\dim H^k(\partial,K)\le\sum_{a+b=k}\dim H^a(\partial,\mathcal H^b K)`$
       for $`k\le3`$.
       - $`\mathcal H^0K`$ and $`\mathcal H^1K`$ are rank-one local systems on
         $`X_H=E_0\setminus\bigcup_{i\ge1}E_i`$, extended by zero. $`X_H`$ is a
         divisor in a smooth variety, so $`L[3]`$ is perverse on it and
         $`H^a_c(X_H,L)=0`$ for $`a<3`$.
       - $`\mathcal H^2K`$ lives on $`\Gamma`$, the four closed edge lines:
         four $`\mathbb P^1`$'s, each meeting its two neighbours only at the
         corners, so $`\Gamma`$ is a cycle with $`\pi_1=\mathbb Z`$. By the
         product structures, $`\mathcal H^2K`$ is locally constant of rank
         one at the corners and at the $`\tilde h`$ as well. So
         $`h^0(\Gamma,\mathcal H^2)=h^1(\Gamma,\mathcal H^2)=1`$ if its
         monodromy around the cycle is 1, and both are 0 otherwise.
       - $`\mathcal H^3K`$ lives on $`\Gamma\cup\{\tilde P\}`$; its sections
         are at most one on each line, one more at each $`\tilde h`$
         (the class $`\omega\,d\log y`$), and one at $`\tilde P`$: at most 9.
         A corner adds none, though its stalk has dimension 2: the basis
         $`\{d\log u\wedge\omega,\ \omega\wedge d\log z_c\}`$ restricts to
         the two adjacent edges by $`\left(\begin{smallmatrix}1&0\\1&1\end{smallmatrix}\right)`$,
         which is injective, so a section is fixed by its values on the
         edges. (Without this the count would be 13 and $`h^3\le21`$.)
       - $`H^*_c(X_H,L)`$: the only boundary points of $`X_H`$ in $`E_0`$
         without normal crossings are the four $`\tilde h`$ (E7); $`\tilde P`$
         lies in $`X_H`$, not on its boundary. At $`\tilde h`$ the stalk of
         the boundary complex of $`X_H`$ (the slice $`y=0`$ of the edge
         model, not a stalk of $`K`$) is $`\mathbb C[-2]\oplus\mathbb C[-3]`$. So
         $`\dim H^4_c(X_H)\le4`$, and $`\chi(X_H)=-3`$ (part 14's E5 and
         the double cover; computed in run 35, see E6) gives
         $`\dim H^3_c(X_H)=3+\dim H^4_c(X_H)\le7`$.
       - Hence $`h^1\le0`$, $`h^2\le1`$, and $`h^3\le7+1+9=17`$. With
         $`\chi=3`$, $`h^4=3+h^3-h^2+h^1\le20`$. $`\blacksquare`$

    *What the finite fields show* (run 27).
    - $`S_r`$, the sum of the characters over $`U_B(\mathbb F_{\ell^r})`$ with
      the quadratic character on $`16G`$, is the alternating trace of
      Frobenius on $`H^*_c`$ (Grothendieck–Lefschetz, as in part 14).
    - *Exploratory.* Run 26's data at $`\eta=0`$ fit exactly
      $`S_r=(\zeta q^3)^r-3(\zeta q^2)^r+q^r+4(\zeta q)^r`$, with $`q=\ell^r`$:
      $`\zeta=-1`$ at $`\ell=3`$ ($`p=\tfrac12`$), $`\zeta=-i`$ at $`\ell=5`$
      ($`p=\tfrac14`$). The form was found on those data, so they are not a
      test.
    - *Registered.* The prediction:
      $`S_r=(\varepsilon q^3)^r-\sum_{k\le3}(d_kq^2)^r+\sum_{j\le5}(g_jq)^r`$
      for one root of unity $`\varepsilon`$ and multisets $`d`$, $`g`$ of roots of
      unity, decided by exhaustive search.
      - It passed at all eight points: $`(\ell,p)=(7,\tfrac13)`$,
        $`(7,\tfrac16)`$, $`(13,\tfrac13)`$, $`(13,\tfrac14)`$, $`(11,\tfrac25)`$,
        $`(13,\tfrac5{12})`$, up to $`\mathbb F_{7^4}`$, $`\mathbb F_{11^3}`$ and
        $`\mathbb F_{13^3}`$; and the two exploratory points extended to
        $`\mathbb F_{5^5}`$ and $`\mathbb F_{3^7}`$, where the new term continues
        the fit with the same $`\zeta`$.
      - Each time exactly one combination matched, of the same shape:
        $`\varepsilon=\zeta`$, $`d=(\zeta,\zeta,\zeta)`$, $`g=(1,\zeta,\zeta,\zeta,\zeta)`$.
        So the reciprocal $`L`$-function is
        $`(1-\zeta\ell^3T)(1-\ell T)(1-\zeta\ell T)^4/(1-\zeta\ell^2T)^3`$.
    - *What it gives* (corrected in part 17):
      - The fit describes the sums; it does not determine the eigenvalues,
        since finitely many sums do not. An earlier version of this part
        placed the fitted eigenvalues in $`H^6_c`$, $`H^5_c`$ and $`H^4_c`$
        and read off $`h^2\ge1`$, $`h^3\ge3`$ and $`h^4\ge5`$. That does not
        follow, even given good reduction.
      - What does follow is weaker: part 17 proves good reduction here
        (Proposition GR), and one sum at each point exceeds the bound that
        $`h^2=0`$ would impose (Lemma E). So $`h^2=1`$ and $`h^4=h^3+2`$ at
        the eight points. $`h^4\ge5`$ is Lemma L's.
    - *Conjecture.* $`(h^2,h^3,h^4)=(1,3,5)`$, the values the fit suggests.
      Then the window's five classes (part 13, Lemma A) span $`H^4(0)`$,
      and Lemma L's bound is sharp. Part 16 proves $`h^4=5`$ at
      $`(s,t,p)=(-1,-3,\tfrac14)`$, by another method, and part 17 then
      proves the conjecture there (Theorem P).
    - The fit suggests that at $`\eta=0`$ the eigenvalues on $`H^4_c`$ have
      weight 2, as at the half-integers (part 14, F2) and unlike generic
      $`\eta`$ (weight 4, part 14, F4).

    *Remarks.*
    - The upper bound is crude: it ignores every differential and every
      connecting map. The finite fields suggest $`(h^2,h^3,h^4)=(1,3,5)`$,
      so that Lemma L's bound would be sharp.
    - The resonance comes from four places, all visible on $`\bar X`$: the
      edges with their points $`\tilde h`$, and the corners (the relation
      $`\beta_i+\beta_{i+1}=-2`$ that made them harmless at the
      half-integers now leaves a class); the cone at infinity $`E_0`$, all
      of $`X_H`$, since the monodromy about $`E_0`$ is trivial at
      $`\eta=0`$ (the largest term of the bound, 7); and its vertex
      $`\tilde P`$.
    - *$`h^*_c(X_H)`$ at two points (run 36).* Review 21's F4 (exploratory) fitted the
      sums over $`X_H`$ with $`(\zeta q^2)^r-3(\zeta q)^r-q^r`$ at three points, which
      suggests $`h^3_c(X_H)=4`$ and $`h^4_c(X_H)=1`$. *Run 36* computes it at two
      points, with criteria fixed before running.
      - At $`\eta=0`$, projection from $`(w{:}Z)=(1{:}0{:}\dots{:}0)`$, which is not on
        $`\bar X`$, makes $`X_H`$ the double cover of the torus
        $`(\mathbb C^*)^3\subset\mathbb P^3`$ branched along $`H_Y`$, and $`L|_{X_H}`$ is
        the pull-back of the system $`L_\beta`$ of $`\prod Z_i^{\beta_i}`$ (no
        monodromy about $`E_0`$). The part invariant under the covering involution
        has no compactly supported cohomology, since $`\beta_i\notin\mathbb Z`$
        (Künneth). So $`H^*_c(X_H,L)\cong H^*_c(U',L')`$, where $`U'\subset\mathbb P^3`$
        is the complement of the coordinate planes and the cone $`G_2=0`$, and $`L'`$
        is $`L_\beta`$ twisted by the sign of $`G_2`$: the system of
        $`u'=x_1^{\beta_1}x_2^{\beta_2}x_3^{\beta_3}g^{-1/2}`$ in the chart $`Z_4=1`$,
        with $`g=16G_2(x,1)`$ (the monodromy about $`Z_4=0`$ is then forced).
      - Step 5's argument also gives $`h^k_c(X_H)=0`$ for $`k\ge5`$: $`X_H`$ is
        affine, so $`H^k(X_H,L)=0`$ for $`k>3`$, and for $`k\ge5`$ $`H^k_c(X_H)`$ is
        $`H^{k-1}`$ of its boundary complex, which is supported at the four points
        $`\tilde h`$, in degrees 2 and 3. With $`h^k_c=0`$ for $`k<3`$ and
        $`\chi(X_H)=-3`$ (E6), $`h^4_c=h^3_c-3`$. Of this document, the
        reduction uses Proposition M's proof (steps 2 to 5, in step 1's
        notation) and E6.
      - The top integration module of $`\mathcal O_{U'}u'`$ is $`H^3(U',L'^\vee)`$
        (its flat sections are $`u'^{-1}\mathbb C`$), dual to $`H^3_c(U',L')`$. It is
        computed as in part 16, in three variables: with run 32's scripts, and again
        from the operators with `geocusp.dmodule_integration` (`cone`, then `gb`
        and `dim` with `--nvars 3`; the controls through the same functions, in
        `tests/test_cone_integration.py`), with the same numbers. It is 4 at
        $`(s,t,p)=(-1,-3,\tfrac14)`$ and $`(-1,-2,\tfrac14)`$, exactly over
        $`\mathbb Q`$ (the kernel lifted and checked against every relation), and 4
        for $`1/u'`$ at the first point, as it must be: $`L'^\vee`$ is the complex
        conjugate of $`L'`$. A control with exponents chosen to be non-resonant (not
        certified) and $`G_2^{-1/3}`$ gives $`3=-\chi(U')`$, and one with no $`G_2`$
        factor gives 3, the value that excision and part 14, step 4, prove.
      - So $`h^3_c(X_H)=4`$ and $`h^4_c(X_H)=1`$ at those points (only $`t/s`$ and
        $`p`$ matter), and there the bound improves to $`h^3\le4+1+9=14`$ and
        $`h^4\le17`$. At the first point part 17 already gives
        $`(h^2,h^3,h^4)=(1,3,5)`$, so the bound adds nothing there; what is new is
        $`h^*_c(X_H)`$ itself, which agrees with F4's reading. The assumptions are
        those of part 16 (Singular's localisation, Gröbner basis and $`b`$-function;
        FLINT's ranks and products; the Oaku–Takayama theorem). Reviewed internally
        (review 27), with its own checks, criteria fixed before them: the operators
        and the localised ideals against $`u'`$; $`\chi(H_Y)=3`$ three ways; 4 again
        at $`(2,5,\tfrac14)`$ and $`(-1,-3,\tfrac13)`$ and in the chart $`Z_1=1`$;
        Singular's own `integralModule` (4); and Macaulay2's `Dintegration` for
        $`1/u'`$, which gives every degree, $`(h^0,h^1,h^2,h^3)=(0,0,1,4)`$, so
        $`h^4_c=1`$ and $`h^5_c=h^6_c=0`$ directly (the dimensions are those of $`u'`$,
        by conjugation).

    *Checks* (run 27, criteria fixed before it).
    - *E, exact* (symbolic $`s,t`$; `integer_eta_data`):
      - E1: $`\det(w^2-16\bar G)=-16s^4t^4(s+t)^4`$;
      - E2: in affine coordinates,
        $`16G=t(s+t)d_1^2+s(s+t)d_2^2-st\,c^2-2st(s+t)m`$, with $`d_1=z_1-z_3`$,
        $`d_2=z_2-z_4`$, $`c=z_1+z_3-z_2-z_4+\tfrac{t-s}2`$ and
        $`m=\tfrac12\sum z_i-\tfrac{s+t}8`$;
      - E3: $`\ker G_2=(1,1,1,1)`$, $`G_1(P)=-4st(s+t)`$, and the Hessian of
        $`w^2-G_2`$ at $`\tilde P`$ has determinant $`64s^2t^2(s+t)^2`$;
      - E4: the corner normal form $`AY^2-kz_az_c`$, $`Ak\ne0`$, at all four
        corners;
      - E7: the kernels of the form restricted to all 31 coordinate
        subspaces are exactly those listed in step 2;
      - E5 (for the remarks): the critical values of $`G`$ on the coordinate
        strata are 0 (corners, edges), $`s^2t(s+t)/16`$ on $`z_1=z_3=0`$,
        $`st^2(s+t)/16`$ on $`z_2=z_4=0`$, and $`s^2t^2/16`$ at the origin.
        The script printed a failure: its own table of expected values listed
        the one-dimensional strata as critical lines, where they have a
        critical point with value 0, as the criterion states. Recorded as a
        failed check (a coding error);
      - E6: $`\chi(X_Y)=0`$, $`\chi(X_H)=-3`$, $`\chi(X)=3`$, with
        $`X_Y=\bar X\setminus(E_1\cup\dots\cup E_4)=X\cup X_H`$. Run 27's
        script took these from part 14's values, so it was not an
        independent check; review 21 confirmed $`\chi(X)=3`$ and
        $`\chi(X_H)=-3`$ by its own count. *Run 35* checks them, with
        $`\chi(\bar X)`$, $`\chi(Y)`$, $`\chi(H_Y)`$, $`\chi(Q)`$,
        $`\chi(U_B)`$ and the generic-fibre value $`\chi(Q_t)=-7`$ that run
        27 registered but did not compute, by two methods that share no code
        with part 14 or run 27 beyond `baikov_gram`. Criteria were fixed
        before running, at
        $`(s,t)=(1,3),(-1,-3),(-\tfrac{11}{10},-\tfrac{29}{10}),(2,5)`$,
        with $`Q_t=\{G=t\}\cap(\mathbb C^*)^4`$ and $`\bar X`$, $`Y`$,
        $`H_Y`$, $`Q`$, $`U_B`$ as above and in part 14:
        - A (all of them): Euler characteristics of projective schemes from
          their CSM classes (Macaulay2, `CharacteristicClasses`), each open
          set as the closure minus its boundary. Over $`\mathbb F_{32749}`$,
          with three random seeds giving identical output (run 35b), at all
          four points: $`\chi(\bar X)=6`$, $`\chi(X)=3`$, $`\chi(X_Y)=0`$,
          $`\chi(X_H)=-3`$; $`\chi(Y)=0`$, $`\chi(H_Y)=3`$, $`\chi(Q)=-3`$;
          $`\chi(Q_t)=-7`$ at two generic $`t`$, $`-6`$ at each of the three
          nonzero critical values of E5, and $`-3`$ at $`t=0`$. This assumes
          that 32749 is a prime of good reduction for these schemes; review
          26 got the same output over $`\mathbb F_{32003}`$ and
          $`\mathbb F_{30011}`$ with other seeds.
        - B ($`\chi(Q_t)`$, $`\chi(Q)`$, $`\chi(U_B)`$): maximum-likelihood
          degrees. $`Q_t`$ is smooth for every $`t`$ ($`G`$ has no critical
          point on $`\mathbb C^4`$) and very affine, so for generic $`u`$ the
          number of critical points of $`\prod z_i^{u_i}`$ on it is
          $`-\chi(Q_t)`$ (Huh), and that of $`\prod z_i^{u_i}G^v`$ on $`U_B`$
          is $`\chi(U_B)`$. For a single $`u`$ the count, with multiplicity,
          is at most the generic one, so it bounds $`|\chi|`$ from below;
          equality needs $`u`$ generic. With exact saturated ideals in
          Singular and the registered vector $`u_1`$: 7, 6 and 3 on $`Q_t`$
          and 3 on $`U_B`$, at all four points. Post hoc, twelve further
          random vectors gave 7 at $`t=\tfrac73`$ and 6 at $`t=\tfrac34`$ at
          $`(1,3)`$, and review 26 got every count again with three more
          vectors at all four points and all six $`t`$, from the
          $`2\times2`$ minors instead of a multiplier.
          `twisted_basis.fibre_critical_count` reproduces 7, 6 and 3 at
          $`(1,3)`$ with sympy, checking that the lex basis is in shape
          position with a squarefree eliminant, so the points are distinct.
        - Exactly, for every $`st(s+t)\ne0`$ (review 26). On each coordinate
          subspace $`L_J=\{z_j=0,\ j\in J\}`$, $`G`$ is a quadratic
          polynomial of one of three kinds, fixed by determinants that are
          monomials in $`s`$, $`t`$, $`s+t`$: linear along the kernel of its
          quadratic part ($`J=\emptyset`$, every fibre $`\mathbb C^3`$);
          nondegenerate, with critical value 0 on the four hyperplanes and
          the four lines, $`s^2t(s+t)/16`$ and $`st^2(s+t)/16`$ on the
          opposite planes, and $`s^2t^2/16`$ at the origin; or the square of
          an affine function on the four adjacent planes. Every fibre is an
          affine quadric times an affine space, with Euler characteristic
          $`1+(-1)^{r-1}`$ off the critical value (rank $`r`$) and 1 on it,
          and $`\chi(Q_t)=\sum_J(-1)^{|J|}\chi(\{G|_{L_J}=t\})`$ is $`-7`$ off
          the critical values, $`-6`$ at each nonzero one (if they are
          distinct) and $`-3`$ at $`t=0`$. The same count for the cone
          $`G_2`$ on the projective coordinate subspaces gives
          $`\chi(H_Y)=3`$. Point counts over $`\mathbb F_{p^2}`$ ($`p\le13`$)
          agree with the polynomials this predicts.
        - So the value at a critical value $`c\ne0`$ is a Morse count: each
          critical point of $`G`$ on a coordinate subspace with value $`c`$
          raises $`\chi(Q_c)`$ by one over the generic value. There are no
          critical values at infinity, since a quadratic polynomial is a
          linear coordinate after an affine change or $`q(y)+c'`$ with $`q`$
          homogeneous, whose fibres off $`c'`$ are isomorphic by scaling. At
          $`c=0`$ the critical set contains the four edge lines: the eight
          Morse points (+1 each) and the four lines (−1 each) give
          $`-7+8-4=-3=\chi(Q)`$.
        - Two failures, recorded. (i) The registered run of A worked over
          $`\mathbb Q`$, where the package's random choices are small
          rationals. It was not reproducible: at $`(-1,-3)`$ it gave
          $`\chi(Q)=-4`$ and, for the same set as $`Q_0`$, $`-3`$; five seeds
          gave $`-4,-3,-3,-3,-3`$. It missed a prediction at three of the
          four points, so the registered rule failed. The rerun over
          $`\mathbb F_{32749}`$, where the package documents its failure
          rate, was registered after this diagnosis. (ii) One of B's two
          registered exponent vectors, $`u_0=(21,-8,47,-34)`$, gave 5 at the
          generic $`t`$ and 4 at the nonzero critical values (3, the full
          count, at $`t=0`$ and on $`U_B`$), at every point; sympy also gives
          5. Adding 1 to any one entry gives 7 and 6 at $`(1,3)`$. A
          hypothesis tying it to adjacent pairs of exponents failed. Review 26
          found, post hoc, that $`u_0`$ kills two adjacent corner exponents
          (part 14), $`2u_1+u_2+u_4=u_1+u_3+2u_4=0`$. On 16 new vectors, all
          eight with two adjacent corner exponents zero gave 5, and all with
          only one of them zero, or only their sum zero, gave 7. Not proved.
        - Incidents: B's first run did not parse (Singular reads
          `9*z1^2/16` as `z1^(2/16)`); $`G`$ and $`t`$ were scaled to integers
          and nothing else changed. A's first run was stopped by a memory
          limit before it printed, and was rerun unchanged with its output
          flushed.
        - So the Euler characteristics that Proposition M uses are checked at
          four points by two methods, and follow for every $`st(s+t)\ne0`$
          from the classification above. The values of $`X`$ also follow from
          $`\chi(Q)=-3`$, $`\chi(U_B)=3`$ and $`\chi(H_Y)=3`$ by the double
          cover, projecting from $`(w{:}Z)=(1{:}0{:}\dots{:}0)`$, which is
          not on $`\bar X`$: $`\chi(X)=2\chi(U_B)+\chi(Q)`$, and
          $`\chi(X_H)=-\chi(H_Y)`$, since the complement of the coordinate
          planes in $`\mathbb P^3`$ is $`(\mathbb C^*)^3`$. Reviewed internally
          (review 26), with corrections: what each method computes, the scope
          (four points; all $`s,t`$ by the classification), why there are no
          critical values at infinity, what one exponent vector proves, the
          perturbations of $`u_0`$, and the incidents. Commands:
          `M2 --script external/macaulay2/euler_strata.m2`,
          `Singular -q external/singular/fibre_ml_degree.sing`,
          `pytest -q tests/test_euler_strata.py` (about five minutes, mostly
          the sympy count).
    - *Code checks:* the sum (a C program tabulating the $`z_4`$ sum through
      $`\kappa=AC/B^2`$) reproduces run 26's eight histograms at
      $`\eta=0`$ and one of F4, and agrees with brute force at
      $`\ell=5,7`$.
    - The test runs `integer_eta_data` and `integer_eta_fit` at $`\ell=3`$
      ($`r\le4`$) and $`\ell=5`$ ($`r\le3`$), with a control that one changed
      count leaves no fit.
    - *Reviewed internally (review 21):* Proposition M stands, with no
      error. Corrections, all made above: why a corner adds no section of
      $`\mathcal H^3K`$; the topology of $`\Gamma`$ and the local
      constancy of $`\mathcal H^2K`$; the projection formula in step 1;
      the criterion stated on $`\bar X`$; which stalk is meant at
      $`\tilde h`$; that E6 is not a check; the remarks; and that reading
      the finite fields uses M.
    - The review's own checks, criteria fixed before them: the determinant
      and all 31 ranks and kernels (R1, R2), the edge, corner and vertex
      models (R3a–c), $`\chi(X)=3`$ and $`\chi(X_H)=-3`$ by its own count
      (R4), the cause of E5's failure (R5) and the corner injectivity, by
      hand (R6); the histograms of run 27 (F1); the same form at six new
      points (F2: $`(\ell,p)=(5,\tfrac14)`$, $`(7,\tfrac13)`$,
      $`(7,\tfrac16)`$, $`(3,\tfrac12)`$, $`(13,\tfrac14)`$,
      $`(13,\tfrac16)`$, with other characters), each with exactly one
      weight-6 eigenvalue (F3); and the $`X_H`$ sums inside the bound (F4).
      All passed except two first runs, both kept:
      - R3a failed first on the review's own coding error (a square root
        sympy did not simplify) and passed on rerun;
      - F1 failed as registered: the criterion did not fix the character
        convention (primitive root, composition with the norm). With the
        convention of run 27 all five histograms agree.

16. *The exact dimension at $`\eta=0`$ at three points, by $`D`$-module integration, and what it gives.*

    **Proposition N.** At $`(s,t)=(-1,-3)`$, $`p=\tfrac14`$ and $`\eta=0`$,
    $`\dim H^4(0)=5`$.

    The proof is a computation in exact arithmetic. It assumes that
    Singular's localisation, Gröbner basis and $`b`$-function over
    $`\mathbb Q`$ are correct, that FLINT's (python-flint, ref. 19) row
    reduction modulo $`p`$ and integer matrix products are correct, and the
    theorem of Oaku and Takayama (refs. 80, 81) that $`D`$-module integration
    computes de Rham cohomology. It does not use Lemma L: Lemma L's lower
    bound is checked by it.

    *Proof (the computation: run 32's scripts, and again
    `geocusp.dmodule_integration`, their code in the repository; see the
    checks).*
    1. *The module.* Ten first-order operators annihilate
       $`u=G^{-1/2}\prod_iz_i^{\beta_i}`$:
       $`A_i=z_iG\partial_i-(az_iG_i+\beta_iG)`$ and
       $`P_{ij}=z_iz_j(G_j\partial_i-G_i\partial_j)-(\beta_iz_jG_j-\beta_jz_iG_i)`$,
       with $`a=\eta-\tfrac12`$ and $`G_i=\partial_iG`$. Off $`G=0`$ they
       generate a holonomic module. Singular's `Dlocalization`
       (dmodloc.lib; ref. 82), at $`G`$ and then at $`z_1z_2z_3z_4`$, returns
       an ideal $`J`$ with $`D/J\cong\mathcal O_{U_B}u`$. Its de Rham complex
       is $`(\Omega^\bullet,d+d\log u)`$, so its top integration is part 13's
       $`H^4(0)`$ itself.
    2. *Up to the last step,* the calls of Singular's `integralModule`
       (dmodapp.lib; refs. 81, 82):
       - the Fourier transform;
       - a Gröbner basis $`\{G_i\}`$ (101 elements) for the weight
         $`(-w,w)`$, $`w=(1,1,1,1)`$, with weighted degrees $`m_i`$ from 3
         down to $`-9`$;
       - the $`b`$-function, with roots 13, 12, 1, 0, so $`l_0=13`$.
    3. *The last step.* After the Fourier transform the roles of the
       $`z_i`$ and the $`\partial_i`$ are exchanged, and integration becomes
       restriction to $`x=0`$ in the new variables $`x`$, with new
       derivations $`\partial`$. $`H^4(0)`$ is the space of polynomials in
       the new $`\partial`$ of degree at most $`l_0`$, 2 380 monomials, modulo
       the relations $`(\partial^aG_i)|_{x=0}`$, $`|a|\le l_0-m_i`$: 421 353
       of them. Since $`\partial^ax^b\partial^c|_{x=0}=[a\ge b]\prod_k\frac{a_k!}{(a_k-b_k)!}\,\partial^{a-b+c}`$,
       each relation comes directly from the terms of $`G_i`$.
       - *At most 5.* The relation matrix has rank 2 375 modulo each of
         three primes ($`2^{61}-1`$ and the two largest primes below
         $`2^{62}`$), which divide no denominator. A rank modulo such a prime
         is at most the rank over $`\mathbb Q`$, so the quotient has dimension
         at most 5.
       - *At least 5.* The kernel modulo the three primes, five vectors
         normalised on the same five free columns (so independent), lifts to $`\mathbb Q`$ by
         the Chinese remainder theorem and rational reconstruction (ref. 85; entries
         of at most 80 bits). Every one of the 421 353 relations vanishes on
         all five lifted vectors, exactly over $`\mathbb Z`$ after clearing
         denominators. So the rank over $`\mathbb Q`$ is at most 2 375.
       $`\blacksquare`$

    *Why not Singular's own last step.* It forms the same 421 353 vectors as
    products in the Weyl algebra and then a module Gröbner basis over
    $`\mathbb Q`$. On this machine (run 28), at the point of Proposition N
    and the same ideal, it reached that step 39 minutes after the
    localisation ($`l_0=13`$) and was still in it almost seven hours later
    (24 December, 10:51). At $`p=\tfrac13`$, $`t=-2`$ and $`-3`$,
    `integralModule` had by then run for 50 and 55 hours after the
    localisation without finishing; those runs do not record their step.
    The controls took 1.4 to 3.5 hours. The roots explain the difference:
    $`\eta=\tfrac13`$ gives $`l_0=1`$ at both points tried (5 columns,
    10 114 relations), $`\eta=\tfrac12`$ gives $`l_0=12`$ and $`\eta=0`$ gives
    $`l_0=13`$. The rank computation took about 1.7 hours per prime and the
    exact check 15 minutes.

    *Extension in $`p`$, at the same $`t/s`$.*
    - $`G(\lambda z;\lambda s,\lambda t)=\lambda^4G(z;s,t)`$, so $`z\to\lambda z`$
      identifies $`(U_B,u)`$ at $`(s,t)`$ and at $`(\lambda s,\lambda t)`$ up
      to a constant factor of $`u`$: only $`x=t/s`$ matters.
    - At $`\eta\in\mathbb Z`$ the local system of $`u`$ is
      $`L_G\otimes f^*C_\mu`$: $`L_G`$ has monodromy $`-1`$ about $`G=0`$,
      $`f=z_2z_4/(z_1z_3)`$ maps $`U_B`$ to $`\mathbb C^*`$, and $`C_\mu`$ is
      the rank-one system on $`\mathbb C^*`$ with monodromy
      $`\mu=e^{2\pi ip}`$. The flat sections of $`d+d\log u`$ are
      $`u^{-1}\mathbb C`$, so $`H^4(0)\cong H^4(U_B,L_G\otimes f^*C_{\mu^{-1}})`$
      (Deligne's comparison, ref. 68). Write $`h^4(\mu)`$ for its dimension.
    - $`U_B`$ has the homotopy type of a finite CW complex of dimension at
      most 4 (ref. 69; finite by the proof of Lemma L). On the cyclic cover defined by $`f`$, its cellular
      cochains with coefficients in $`L_G`$ form a bounded complex of free
      $`\mathbb C[\mu^{\pm1}]`$-modules of finite rank, and specialising
      gives the cochains at each $`\mu`$; the top degree is 4. So
      $`h^4(\mu)=c_4-\operatorname{rank}d^3(\mu)`$, and $`h^4`$ equals its
      generic value except at finitely many $`\mu`$, where it is larger.
    - At $`\mu=i`$ ($`p=\tfrac14`$) it is 5, so the generic value is at most
      5. Lemma L gives at least 5 for every $`p\notin\mathbb Z`$. So, for
      spacelike $`(s,t)`$ with $`t/s=3`$, $`\dim H^4(0)=5`$ for all
      $`p\notin\mathbb Z`$ outside a finite set modulo 1, and so is
      $`\dim H^4`$ at every $`\eta\in\mathbb Z`$ (multiplication by $`G^k`$
      identifies the cohomology at $`\eta`$ and $`\eta+k`$). Which values of
      $`p`$ are exceptional is not settled.

    *Extension in $`x=t/s`$.* Constancy in
    $`x`$ would follow if the family $`(U_B,L)`$ were topologically locally
    trivial over the spacelike values of $`x`$. Lemma A states the same
    property on a punctured disc around $`t=0`$; over the whole spacelike
    range it is not proved here. A route: the compactified pairs
    $`(\bar X;E_0,\dots,E_4)`$ of part 15 have the same local models at every
    $`x`$ with $`st(s+t)\ne0`$ (the exact data E1, E3, E4 and E7 are symbolic
    in $`s,t`$), so Thom–Mather would give it once a Whitney stratification
    of the total space, with the projection submersive on the strata, is
    written down.

    *What it gives* (part 13, Proposition T\*, which proves the remark
    "Without (T), if $`\dim H^4(0)=5`$" after Theorem C).
    - Where $`\dim H^4(0)=5`$, $`\Lambda/\eta\Lambda`$ is the common kernel
      of $`\tau_1`$ and $`\tau_2`$, and the leading coefficient
      $`(\eta^2[\Sigma])(0)`$ is $`\kappa`$ times the torus class
      $`(2\pi i)^{-2}\big(N+gN+\tfrac12(F_1+F_2+gF_1+gF_2)\big)`$. So
      $`[\Sigma]\in\eta^{-2}c+\eta^{-1}\Lambda`$ for every holomorphic family
      $`c\in\Lambda`$ with that value.
    - This holds at $`(s,t,p)=(-1,-3,\tfrac14)`$, $`(-1,-3,\tfrac13)`$ and
      $`(-1,-2,\tfrac13)`$, and at $`t/s=3`$ and $`t/s=2`$ for all but
      finitely many $`p`$ modulo 1. By part 18 (Proposition LT) it holds at
      $`p=\pm\tfrac14,\pm\tfrac13`$, and for all but finitely many $`p`$ modulo
      1, at every spacelike $`(s,t)`$.
    - Proposition Φ's five classes $`v_{p-1}`$, $`v_p`$, $`\tau_1`$,
      $`\tau_2`$, $`\Phi_0`$ are then a basis of $`H^4(0)`$, so the
      exactness of $`(K+z)\tilde gw`$ (the remark after Proposition Φ)
      holds there without the window.
    - Lemma L's bound is sharp there: its torsion module has exactly two
      cyclic summands, and $`h^3=h^2+2`$
      ($`\chi=3`$, $`H^0=H^1=0`$). With $`h^2\le1`$ (Proposition M),
      $`(h^2,h^3)`$ is $`(0,2)`$ or $`(1,3)`$. It is $`(1,3)`$ (part 17,
      Theorem P): one finite-field sum at this point excludes $`h^2=0`$,
      with the good reduction that Proposition GR proves.
    - Not settled: (T) itself, that is, that the tube sums are such
      families; and the chain-level form.

    *Checks* (run 32; criteria fixed before it, with additions recorded as
    made after registration; run 28 for the localisations).
    - *Calibrations:* four Singular-localised examples with known
      dimensions 1, 2, 1, 3. For each, the exact rank over $`\mathbb Q`$
      equals the rank modulo the primes. Two of them (dimensions 1 and 1)
      have no relations at all, so for them this comparison cannot fail.
    - *Controls:* the same ideals' pipeline at four points where the
      dimension is known to be 3.
      - $`\eta=\tfrac13`$ at $`(t,p)=(-2,\tfrac13)`$ and $`(-3,\tfrac14)`$,
        with $`l_0=1`$ (Proposition K). Both give 3, exactly over
        $`\mathbb Q`$. Singular's `integralModule` and Risa/Asir's
        `nk_restriction.integration` (ref. 84) give 3 on the first, and
        Singular gives 3 on the second.
      - $`\eta=\tfrac12`$ at $`(-3,\tfrac14)`$ and $`(-2,\tfrac13)`$, with
        $`l_0=12`$, 337 628 relations in 1 820 coordinates
        (Proposition K′). Both give 3, exactly over $`\mathbb Q`$ (the kernel
        lifted from the three primes and checked against every relation).
    - *Consistency checks* on every ideal:
      - $`l_0`$ equals the one Singular's `integralModule` printed for the
        same ideal;
      - the weighted degrees equal its printed ones (101 entries; the
        vectors are the same at all five points, so this catches parsing
        and file errors but cannot tell the ideals apart);
      - Singular reads every Gröbner basis element back unchanged from the
        parsed form;
      - the rank modulo each prime never exceeded $`N-5`$ at $`\eta=0`$ or
        $`N-3`$ at $`\eta=\tfrac12`$.
    - *A check that can fail:* with one entry of a kernel vector changed,
      the exact check finds nonzero products. (The review's first version of
      this control changed an entry in a column that its sample of rows did
      not reach and found none; that failure of the control is recorded,
      and the replacement found 28.)
    - *The module in the repository* (registered after review 24, before
      running). The numbers above came from run 32's scripts; the same
      computation was then run with `geocusp.dmodule_integration` alone,
      from the shipped ideal
      `external/singular/dmodule/localised_s-1_t-3_p1_4_eta0.txt`. Its
      Gröbner basis files were byte-identical to run 32's (101 elements,
      roots 13, 12, 1, 0); the rank was 2 375 at each of the three primes,
      with the lower bound 5 checked after every batch; and the exact check
      printed `dim_p [5, 5, 5], nonzero_products 0, dim 5`. In all it took
      2.1 hours (the basis 11 minutes, the three ranks 1.6 hours in
      parallel, the exact check 15 minutes). Passed.
    - *Recorded:*
      - Step 2 of the registration listed all four controls before the
        $`\eta=0`$ result was read; it was read after two. The other two
        passed afterwards.
      - A first draft of this part said all four controls had passed while
        the last was still running (review 24). It passed later, at all
        three primes and exactly over $`\mathbb Q`$; the record states when.
      - Not done, though registered as required to agree: Singular's
        `integralModule` and Risa/Asir's integration on the same ideal, and
        Singular's and Macaulay2's (ref. 83) at $`(s,t,p)=(-1,-3,\tfrac13)`$,
        $`\eta=0`$. All were ended unfinished on 25 December, after 22 hours
        (Asir) to three days (Singular at $`p=\tfrac13`$), when the system's
        out-of-memory daemon stopped the session that held them. Three were
        relaunched unchanged on 27 and 28 December: Singular's and Asir's at
        $`p=\tfrac14`$, and Macaulay2's at $`p=\tfrac13`$. The first attempts
        were lost to a memory kill and a machine restart. None of the three
        finished, and none is running (30 December 2026), so the value 5 at
        $`\eta=0`$ still rests on this pipeline alone.
      - Registered before computing: the same computation, with run 32's
        scripts from a new Singular localisation at each point (these ideals
        are not shipped), at $`(-1,-3,\tfrac13)`$, a test of the extension in
        $`p`$ at another $`\mu`$, and at $`(-1,-2,\tfrac13)`$, a test of the
        extension in $`x`$. The prediction was 5 at both, and both gave 5. At each, the
        basis has 101 elements with roots 13, 12, 1, 0; the rank is 2 375 at
        the three primes; and the five kernel vectors, lifted to
        $`\mathbb Q`$, annihilate all 421 353 relations. So
        $`\dim H^4(0)=5`$ at $`(-1,-3,\tfrac13)`$ and $`(-1,-2,\tfrac13)`$,
        under the same assumptions: no exceptional $`p`$ and no dependence on
        $`x`$ showed up there. The comparison with run 28's printed $`l_0`$
        and degree vector was not available at these points, since run 28's
        jobs there printed neither. By the extension in $`p`$ above, the
        value at $`(-1,-2,\tfrac13)`$ gives $`\dim H^4(0)=5`$ at $`t/s=2`$ too,
        for all $`p\notin\mathbb Z`$ outside a finite set modulo 1. Step 5
        used the reviewed pipeline unchanged; its results were not reviewed
        separately before review 28 checked the record.
    - The test runs the calibrations (with a 3-variable one that carries the
      basis through many batches), the relation formula against the action
      on exponentials, the operators on $`u`$ with a control at a wrong
      $`p`$, the corrupted-kernel control, the refusal of a rank above the
      lower bound (also when only the last batch reaches it) and of saved
      ranks or kernels that belong to another basis, and, with Singular,
      the Gröbner-basis script on a calibration (the localisation script is
      not run there).
    - *Reviewed internally (review 23)* before any $`\eta=0`$ result:
      sound, with optional additions, all adopted. One correction: the
      first criteria said the integration computes the dual local system.
      It computes $`H^4(0)`$ itself (step 1).
    - *Reviewed internally (review 24)* after the result: no mathematical
      error. The review reproduced both bounds with its own code: its own
      parser, a recursive relation builder in place of the closed formula,
      its own lift, and a rank of 2 375 from every 20th relation modulo a
      prime the run did not use. Corrections, all made above:
      - the overclaim for other $`t/s`$;
      - "modulo 1";
      - the record of the last control;
      - which code produced the numbers;
      - two gaps in the module (the lower-bound check at the last batch,
        and saved ranks not tied to their basis), which did not affect the
        run;
      - wording.

17. *Good reduction at the integers, and the dimensions at two points.*
    Part 15 reads its finite-field sums "given good reduction". This part
    proves good reduction for part 15's double cover at every odd prime
    $`\ell`$ not dividing $`st(s+t)`$. It also corrects how the sums were
    read: finitely many sums do not determine the Frobenius eigenvalues,
    but one sum can exclude $`h^2=0`$.

    **Proposition GR.** Let $`s,t`$ be integers with $`st(s+t)\ne0`$, let
    $`\ell`$ be an odd prime not dividing $`st(s+t)`$, let $`N\ge2`$ be prime
    to $`\ell`$ and $`a`$ prime to $`N`$, and let $`\eta\in\mathbb Z`$. Let
    $`L_\chi`$ be part 15's Kummer sheaf on $`U_B\otimes\bar{\mathbb F}_\ell`$:
    $`\psi^{\mp a}`$ on $`z_1,z_3`$ and $`\psi^{\pm a}`$ on $`z_2,z_4`$, with
    $`\psi`$ of order $`N`$, and the quadratic character on $`16G`$, with
    coefficients in $`\bar{\mathbb Q}_\lambda`$ for a prime $`\lambda\ne\ell`$.
    Then for every $`k`$,
    $`\dim H^k(U_B\otimes\bar{\mathbb F}_\ell,L_\chi)=\dim H^k(U_B(\mathbb C),L)`$,
    and the same holds with compact supports. Here $`L`$ is part 13's local
    system at the same $`(s,t)`$, at $`\eta`$ and $`p=a/N`$.

    *Proof.*
    1. *The double cover.* As in Proposition M, step 1, which holds in
       étale cohomology with $`\bar{\mathbb Q}_\lambda`$ coefficients for
       $`\ell`$ odd: $`H^*(U_B,L)\cong H^*(X,L_z)`$ over $`\bar{\mathbb F}_\ell`$
       and over $`\mathbb C`$, and likewise with compact supports. Here
       $`X=\{w^2=16G\}`$, and $`L`$ depends on $`\eta`$ only through
       $`e^{2\pi i\eta}=1`$.
    2. *The base.* Let $`R`$ be the strict henselisation of
       $`\mathbb Z[\zeta_N]`$ at a prime over $`\ell`$. It is a strictly
       henselian discrete valuation ring with residue field
       $`\bar{\mathbb F}_\ell`$, and its fraction field $`K`$ has
       characteristic 0. The quadric $`\bar X=\{w^2=\bar G\}\subset\mathbb P^5`$
       is smooth over $`\mathbb Z[1/(2st(s+t))]`$, since its determinant is
       $`16s^4t^4(s+t)^4`$. So $`\bar X_R`$ is smooth and projective over
       $`R`$, and $`X=\bar X\setminus(E_0\cup\dots\cup E_4)`$.
    3. *The resolution.* Let $`\tilde X\to\bar X_R`$ blow up the vertex
       $`\tilde P`$ (an $`R`$-point), and then the strict transforms of the
       planes $`\Pi_{12},\Pi_{23},\Pi_{34},\Pi_{41}`$, in this order.
       - *The planes.* On $`\{Z_i=Z_{i+1}=0\}`$ the form has rank one:
         $`\bar G=\varphi_{i,i+1}^2`$, with
         $`\varphi_{i,i+1}=st\,Z_0-t\,Z_o-s\,Z_e`$, where $`Z_o`$ and $`Z_e`$
         are the other two coordinates of odd and of even index. So
         $`E_i\cap E_{i+1}`$ is the two planes $`w=\pm\varphi_{i,i+1}`$, which
         meet along the edge line $`\{Z_i=Z_{i+1}=w=\varphi_{i,i+1}=0\}`$.
         $`\Pi_{i,i+1}`$ is the plane $`w=+\varphi_{i,i+1}`$, defined over
         $`\mathbb Z`$.
       - *Claim:* the total transform $`D`$ of the $`E_i`$ has normal
         crossings relative to $`R`$ (SGA 1 XIII 2.1, ref. 73). That is,
         étale-locally on $`\tilde X`$, $`D`$ is a union of coordinate
         hyperplanes of a smooth $`R`$-scheme.
       - *Only the special fibre needs checking.* The set where the claim
         fails is closed, and so is its image in $`\operatorname{Spec}R`$,
         because $`\tilde X`$ is proper. A nonempty closed set contains the
         closed point. At a point of the special fibre the claim says that
         the local equations of the components through it have independent
         differentials on $`\tilde X\otimes\bar{\mathbb F}_\ell`$. That
         $`\tilde X`$ is smooth over $`R`$ is shown below with the models:
         each centre is, étale-locally over $`R`$, a coordinate subspace of
         a chart that is étale over affine space. So the special fibre of
         $`\tilde X`$ is the iterated blow-up of that of $`\bar X`$.
       - *Away from the centres.* In characteristic $`\ne2`$, the $`E_i`$
         with $`i\in I`$ fail to meet transversally at $`x\in\bar X`$ exactly
         when $`x`$ lies in the kernel of the form restricted to
         $`\{Z_I=0\}`$, with $`w=0`$. The reason is that the tangent
         hyperplane at $`x`$ is given by the form (Proposition M, step 2).
         - For all 31 sets $`I`$, run 33 (GR-E) gives the rank of the
           restricted form a maximal minor of the shape
           $`\pm2^as^bt^c(s+t)^d`$. It also gives the kernel a basis with
           such a minor.
         - So the kernels modulo $`\ell`$ are the reductions of the
           rational ones: the vertex, the four corners, the four edge lines,
           and the four points $`\tilde h`$ on them. All but the vertex lie
           in the centres, and the vertex lies in none of them.
       - *The vertex.* Near $`\tilde P`$ take $`Z_1=1`$ and $`y_j=Z_j-1`$.
         - Since $`\partial\bar G/\partial Z_0(\tilde P)=-4st(s+t)\ne0`$,
           the functions $`(w,y_2,y_3,y_4)`$ are coordinates on $`\bar X`$.
         - $`E_0`$ is exactly $`\{w^2=\bar G_2(0,y)\}`$, because $`P`$ is in
           the kernel of $`\bar G_2`$. This cone has Hessian
           $`64s^2t^2(s+t)^2`$, nondegenerate modulo $`\ell`$.
         - Over $`R`$, which is strictly henselian with 2 invertible, the
           form diagonalises to $`x_1^2+\dots+x_4^2`$. Blowing up the origin
           gives normal crossings over $`\mathbb Z[1/2]`$ (GR-M).
       - *The open edge lines, and $`\tilde h`$.* Write
         $`x_\pm=w\mp\varphi_{i,i+1}`$, so that
         $`w^2-\varphi_{i,i+1}^2=x_+x_-`$. The difference
         $`\bar G-\varphi_{i,i+1}^2`$ equals $`Z_iA+Z_{i+1}B`$, with $`A,B`$
         linear.
         - On the edge line, $`A=\partial\bar G/\partial Z_i`$ and
           $`B=\partial\bar G/\partial Z_{i+1}`$. Each vanishes at exactly
           one of the line's two corners and equals $`-4st(s+t)`$ at the
           other (GR-E).
         - So off the corners, with $`u=Z_iA`$: $`E_i=\{u=0\}`$,
           $`E_{i+1}=\{u=x_+x_-\}`$ and $`\Pi_{i,i+1}=\{u=x_+=0\}`$.
         - The functions $`(u,x_+,x_-,\vartheta)`$ are coordinates on
           $`\bar X`$. Along the affine part of the line, with $`\vartheta`$
           the remaining coordinate of lower index, the Jacobian of the
           equation and these four functions is $`2s\,AB`$ (and $`-2t\,AB`$
           on the edge 41). At $`\tilde h`$, with
           $`\vartheta=Z_0`$, it is $`-32st^2(s+t)^2`$ or $`-32s^2t(s+t)^2`$
           (GR-E).
         - $`\tilde h`$ is the line's only point at infinity, and it has the
           other two coordinates nonzero; on the affine part they vanish only
           at the corners. So no other $`E_j`$ meets the open edge line, and
           $`E_0=\{\vartheta=0\}`$ at $`\tilde h`$.
         - The blow-up of $`\{u=x_+=0\}`$ has normal crossings over
           $`\mathbb Z`$, with or without $`E_0`$ (GR-M).
       - *The corners.* Take the corner $`c_i`$, at
         $`z_{i-1}=z_i=z_{i+1}=0`$ and $`z_{i+2}=r_0`$, in the affine chart
         and the normalisation $`16G`$, with indices modulo 4.
         - There $`\partial(16G)/\partial z_i=-4st(s+t)`$ and the other
           partials vanish.
         - Write $`16G=Q_c+z_iH`$ with $`Q_c=16G|_{z_i=0}`$; then
           $`H(c_i)=-4st(s+t)`$, and $`z_i=(w^2-Q_c)/H`$ on $`\bar X`$.
         - $`Q_c=AY^2+k\,z_{i-1}z_{i+1}`$, with
           $`Y=z_{i+2}-r_0+\alpha z_{i+1}+\gamma z_{i-1}`$ and
           $`\alpha,\gamma`$ $`\ell`$-integral. For $`i`$ odd,
           $`(A,r_0,k)=(t^2,s,-4s(s+t))`$; for $`i`$ even,
           $`(s^2,t,-4t(s+t))`$ (GR-E).
         - With $`x_\pm=\sqrt A\,Y\mp w`$, where $`\sqrt A=t`$ or $`s`$:
           $`w^2-Q_c=-(x_+x_-+k\,z_{i-1}z_{i+1})`$. So
           $`E_i=\{k\,z_{i-1}z_{i+1}=-x_+x_-\}`$,
           $`E_{i-1}=\{z_{i-1}=0\}`$ and $`E_{i+1}=\{z_{i+1}=0\}`$.
         - The Jacobian of the equation and $`(z_{i-1},z_{i+1},x_+,x_-)`$
           is $`\pm8st^2(s+t)`$ or $`\pm8s^2t(s+t)`$ (GR-E). So these are
           coordinates on $`\bar X`$.
         - No other $`E_j`$ passes, since $`r_0`$ is a unit. After rescaling
           $`x_+`$ the model is $`z_{i-1}z_{i+1}(z_{i-1}z_{i+1}-x_+x_-)=0`$.
         - The planes of the two edges at $`c_i`$ are
           $`\{z_{i-1}=0,x_\pm=0\}`$ and $`\{z_{i+1}=0,x_\pm=0\}`$, for some
           choice of signs. All four choices, blown up in either order, have
           normal crossings over $`\mathbb Z`$ (GR-M).
       - *Elsewhere on the centres.* Off the edge lines a centre has
         $`w\ne0`$. There the $`E_i`$ meet transversally, and each centre
         through the point is, locally, the intersection of two of them.
         - In coordinates in which the $`E_i`$ are coordinate hyperplanes,
           the centres are coordinate subspaces. Blowing up strict
           transforms of such subspaces, one after another, keeps normal
           crossings and smoothness, since these are star subdivisions of a
           smooth fan.
         - The configurations that occur:
           - all four planes pass through the point $`(w,z)=(st,0)`$, and
             none through $`(-st,0)`$;
           - adjacent planes $`\Pi_{i-1,i}`$ and $`\Pi_{i,i+1}`$ meet along a
             line through $`c_i`$ and that point;
           - an edge line meets the other planes only at its own corners.
         - GR-M checks the configurations "12 then 23" and "all four", with
           the chart counts of the fan.
    4. *Specialisation* (refs. 73, 86). Let $`j:X_R\to\tilde X`$,
       $`g:\tilde X\to\operatorname{Spec}R`$ and $`f=gj`$. The Kummer sheaf
       $`L_z`$ on $`X_R`$ has order prime to $`\ell`$, so it is tamely
       ramified along $`D`$. Take coefficients $`\Lambda=\mathcal O/\pi^n`$,
       where $`\mathcal O`$ is a complete discrete valuation ring containing
       $`\mathbb Z_\lambda[\zeta_N]`$, with uniformiser $`\pi`$.
       - By Illusie's Appendice to Th. finitude, 1.3.3 (i) (5.1.3, example
         3 (i), in the re-typeset edition), the formation of $`Rj_*L_z`$
         commutes with every base change.
       - By proper base change (SGA 4 XII 5.1), so does that of
         $`Rf_*L_z=Rg_*Rj_*L_z`$.
       - $`f`$ is smooth, hence locally acyclic (SGA 4 XV 2.1). The same
         holds relative to $`L_z`$, which is constant on a strict
         localisation.
       - By the Appendice, 2.4 (5.2.4), the specialisation map
         $`R\Gamma(X\otimes\bar{\mathbb F}_\ell,L_z)\to R\Gamma(X\otimes\bar K,L_z)`$
         is an isomorphism. Take the limit over $`n`$ and invert $`\pi`$.
       - Compact supports follow by Poincaré duality on the two smooth
         fibres (SGA 4 XVIII 3.2.5), applied to the dual Kummer sheaf.
    5. *To $`\mathbb C`$.*
       - Fix an embedding $`\bar K\to\mathbb C`$. Then
         $`H^*(X\otimes\bar K,L_z)\cong H^*(X\otimes\mathbb C,L_z)`$
         (SGA 4 XVI 1.6), which is $`\cong H^*(X(\mathbb C),L_z^{\rm an})`$
         (SGA 4 XVI 4.1). With compact supports, apply Poincaré duality once
         more, on $`X(\mathbb C)`$.
       - $`L_z^{\rm an}`$ is $`\mathcal O\otimes`$ a local system of
         $`\mathbb Z[\zeta_N]`$-modules with monodromies $`\zeta_N^{\pm a}`$.
         So the rank of its cohomology is the dimension over
         $`\mathbb Q(\zeta_N)`$, which equals the complex dimension for
         every embedding $`\zeta_N\mapsto e^{2\pi ik/N}`$. That is part 13's
         $`L`$ at $`p=ka/N`$, for every $`k`$ prime to $`N`$, and in
         particular at $`p=a/N`$. $`\blacksquare`$

    *Remarks.*
    - The only primes the proof excludes are 2 and those of $`st(s+t)`$.
      Every condition the models use factors as $`\pm2^as^bt^c(s+t)^d`$
      (GR-E), and the models need only 2 inverted (GR-M).
    - The proof uses computer algebra: sympy for the exact conditions, and
      Singular's standard bases over $`\mathbb Z`$ for the models.
    - The proposition covers part 15's spaces. Part 14's statements at the
      half-integers are proved over $`\mathbb C`$ (Proposition K′), so its
      finite fields remain evidence for them. Its compactification, which
      includes the branch divisor, is not treated here.
    - *Which sheaf a sum computes.* Suppose $`N\mid\ell-1`$. Every character
      of $`\mathbb F_{\ell^r}^\times`$ of order dividing $`N`$ is
      $`\psi\circ\mathrm{Norm}`$ for a character $`\psi`$ of
      $`\mathbb F_\ell^\times`$. So each sum $`S_r`$ is a Frobenius trace for
      one of the proposition's sheaves, whatever generator the code chooses
      at level $`r`$.

    **Lemma E.** Let $`(s,t,\ell)`$ be as in Proposition GR, with
    $`N\mid\ell-1`$, $`\eta\in\mathbb Z`$ and $`p=a/N\notin\mathbb Z`$. Write
    $`h^k=\dim H^k(U_B(\mathbb C),L)`$, let $`S_r`$ be part 15's sum over
    $`U_B(\mathbb F_q)`$, and let $`q=\ell^r`$. If $`h^2=0`$, then
    $`|\iota(S_r)|\le h^4q^2+h^3q^{5/2}`$ for every $`r`$ and every
    embedding $`\iota:\mathbb Q(\zeta_N)\to\mathbb C`$.

    *Proof.*
    - $`S_r=\sum_k(-1)^k\operatorname{Tr}(F^r\mid H^k_c(U_B\otimes\bar{\mathbb F}_\ell,L_\chi))`$
      (Grothendieck–Lefschetz, ref. 73).
    - $`H^k_c=0`$ for $`k<4`$. This follows from SGA 4 XIV 3.2 for the
      affine $`U_B`$ of dimension 4, with duality.
    - $`H^k_c=0`$ for $`k=7,8`$, being dual to $`H^1`$ and $`H^0`$. These
      vanish by Proposition M and Proposition GR.
    - $`H^4_c,H^5_c,H^6_c`$ have dimensions $`h^4,h^3,h^2`$, by duality and
      Proposition GR. The dual local system has the same dimensions, being
      the complex conjugate.
    - $`L_\chi`$ is pure of weight 0 for every $`\iota`$, since its traces
      are roots of unity. So $`H^k_c`$ has weights at most $`k`$ (Weil II,
      3.3.1), and every eigenvalue of $`F^r`$ on it has
      $`|\iota(\alpha)|\le q^{k/2}`$.
    - If $`h^2=0`$, then
      $`S_r=\operatorname{Tr}(F^r\mid H^4_c)-\operatorname{Tr}(F^r\mid H^5_c)`$,
      and the bound follows. $`\blacksquare`$

    *Corollary.* Suppose some $`|\iota(S_r)|`$ exceeds $`20q^2+17q^{5/2}`$.
    Then $`h^2=1`$ and $`h^4=h^3+2`$.
    - The bound applies because $`h^4\le20`$ and $`h^3\le17`$
      (Proposition M).
    - So $`h^2\ge1`$, and Proposition M gives $`h^2\le1`$.
    - Then $`\chi=3`$ and $`H^0=H^1=0`$ give $`h^4=h^3+2`$.

    **Theorem P.** At $`(s,t,p)=(-1,-3,\tfrac14)`$ and every
    $`\eta\in\mathbb Z`$: $`H^0=H^1=0`$, $`\dim H^2=1`$, $`\dim H^3=3`$ and
    $`\dim H^4=5`$.

    *Proof.*
    - The map $`z\mapsto-z`$ identifies $`(U_B,L)`$ at $`(-1,-3)`$ with that
      at $`(1,3)`$. Indeed $`G(-z;-s,-t)=G(z;s,t)`$, and the local systems of
      $`z_i`$ and $`-z_i`$ are isomorphic.
    - Proposition N gives $`h^4=5`$.
    - Take $`\ell=13`$ or $`\ell=5`$ (neither divides $`2st(s+t)=24`$),
      $`N=4`$ and $`a=1`$.
    - If $`h^2`$ were 0, then $`h^3=h^4-3=2`$ ($`\chi=3`$, Proposition M),
      and Lemma E would give $`|S_2|\le5q^2+2q^{5/2}`$.
    - Run 33 computed $`S_2`$ exactly at both primes. In both embeddings
      (Arb), $`|S_2|`$ exceeds that bound by a factor 5.36 at
      $`\ell=13`$ and 1.47 at $`\ell=5`$. Review 25 recomputed both sums
      with its own code.
    - So $`h^2=1`$ and $`h^3=h^4+h^2-3=3`$. $`\blacksquare`$

    The proof inherits Proposition N's computations.

    *What it gives.*
    - Part 15's conjecture holds at the point of Proposition N, and Lemma
      L's bound is sharp there with $`(h^2,h^3)=(1,3)`$. Part 16's other
      alternative, $`(0,2)`$, is excluded there.
    - At run 27's eight points, $`h^2=1`$ and $`h^4=h^3+2`$, by the
      Corollary.
      - The points, as $`(s,t;p)`$, are $`(1,1;\tfrac13)`$,
        $`(1,2;\tfrac16)`$, $`(1,3;\tfrac13)`$, $`(2,1;\tfrac14)`$,
        $`(1,1;\tfrac25)`$, $`(1,4;\tfrac5{12})`$, $`(1,2;\tfrac14)`$ and
        $`(1,1;\tfrac12)`$, each also at $`kp`$ for $`k`$ prime to $`N`$.
      - Up to the sign of $`(s,t)`$ they are spacelike.
      - The sums used are run 27's at the first $`r`$ that passes. There
        $`|S_r|/(20q^2+17q^{5/2})`$ is 1.015 at the two points with
        $`\ell=7`$ ($`r=3`$), and between 1.39 and 2.69 at the others, in
        every embedding (Arb).
      - Those sums were recomputed with the repository's code. They agree
        exactly with run 27's at all eight points: $`(1,1;\tfrac13)`$,
        $`(1,2;\tfrac16)`$, $`(1,2;\tfrac14)`$, $`(1,1;\tfrac12)`$,
        $`(1,1;\tfrac25)`$, and at $`\ell=13`$ $`(1,3;\tfrac13)`$,
        $`(2,1;\tfrac14)`$ and $`(1,4;\tfrac5{12})`$. The last three took six
        to seven hours each; earlier attempts were lost to a memory kill and
        a machine restart.
    - One of them, $`(1,3;\tfrac13)`$, is part 16's second registered point
      $`(-1,-3,\tfrac13)`$. There $`h^2=1`$ and $`h^4=h^3+2`$, and part 16
      now gives $`h^4=5`$ there, so $`(h^2,h^3,h^4)=(1,3,5)`$ at
      $`(-1,-3,\tfrac13)`$ as well. The $`h^2`$ and $`h^4-h^3`$ there rest on
      a recomputed sum, which equals run 27's exactly.
    - Not settled: $`h^3`$ at the other values of $`p`$. The dimensions do not
      depend on $`t/s`$ (part 18).

    *Checks* (run 33; criteria fixed before it).
    - *GR-E* (exact, symbolic $`s,t`$; `unit_conditions`).
      - Run 33 had 143 items. The module has 163: 101 values, each of the
        shape $`\pm2^as^bt^c(s+t)^d`$, and 62 identities.
      - The values include:
        - the determinant $`16s^4t^4(s+t)^4`$;
        - all 31 ranks and kernels, with the dimensions of part 15's E7;
        - the edge forms $`\varphi`$;
        - $`\partial\bar G/\partial Z`$ at the corners, $`-4st(s+t)`$;
        - the corner data $`(A,r_0,k)`$;
        - the vertex Hessian $`64s^2t^2(s+t)^2`$;
        - the Jacobians of the coordinates at the corners, along the
          edges and at $`\tilde h`$.
    - *GR-M* (Singular's standard bases over $`\mathbb Z`$;
      `model_resolutions`). Every chart of every model has normal crossings
      after inverting nothing, or 2 at the vertex.
      - The models: the edge, with and without $`E_0`$; the corner, with
        four plane choices and both orders; and the three strata
        configurations ("12, 34" is not needed).
      - The controls fail, as they must: the unresolved edge, corner and
        vertex.
    - *GR-F* (a check that can fail: over $`\mathbb F_\ell`$, from
      Jacobians, without the kernel criterion; `nc_locus_mod_l`).
      - At nine points it gives the predicted locus in all 32 sets
        (including the singular locus of $`\bar X`$): the eight of run 27 and
        $`(1,3)`$ modulo 5.
      - At the control $`(1,4)`$ modulo 5, where $`s+t\equiv0`$, 14 of the
        32 disagree.
    - *F1* (registered). All eight points pass in every embedding. The
      first $`r`$ that passes is 3, 3, 3, 3, 3, 3, 4 and 6.
      - At each point, the $`r=1`$ histogram, recomputed with the
        repository's `character_sum`, equals run 27's.
      - Registered after review 25: the histogram at the first passing
        $`r`$, recomputed, must equal run 27's. It does at all eight points
        ($`\ell=7`$ twice, $`\ell=5`$, $`\ell=3`$, $`\ell=11`$, and three at
        $`\ell=13`$).
    - *F2* (registered, the new point).
      - (a) passes at both primes.
      - (b) passes at $`\ell=5`$ ($`r=4`$, factor 1.40) and at $`\ell=13`$
        ($`r=3`$, factor 2.69; about six hours, after earlier attempts were
        lost), in both embeddings (Arb). So $`h^2=1`$ and $`h^4=h^3+2`$
        hold at this point without Proposition N, at both primes.
      - (c), exploratory: part 15's fit finds exactly one combination of
        part 15's shape at each prime: $`\zeta=i`$ at $`\ell=5`$
        ($`r=1`$ to 4), and $`\zeta=-1`$ at $`\ell=13`$ ($`r=1`$ to 3).
    - *Control:* at $`\eta=\tfrac12`$, $`|S_r|\le3q^2`$ ($`\ell=13`$,
      $`r=1,2`$), so the inequality does not hold there. This is expected
      from part 14's fits; good reduction at $`\eta=\tfrac12`$ is not proved
      here.
    - *Review 25* (internal) found no error in the proofs. Its own checks:
      - an independent blow-up program over $`\mathbb Z`$ for the models;
      - a global blow-up in the coordinates of $`\bar X`$ over
        $`\mathbb F_{13}`$ and $`\mathbb F_5`$, which has normal crossings on
        the chart $`Z_0=1`$ with all four planes, and on the chart at
        infinity away from the vertex;
      - the sums at $`\ell=5`$ and 13, $`r=1,2`$, by brute force.

      It found the following, all corrected here:
      - a bug in the models (below);
      - a wrong description of where the centres meet;
      - slips in the corner normalisation, with one sign;
      - the étale-coordinate Jacobians, which were registered for run 33
        but not computed (now in GR-E);
      - missing citations;
      - overstatements.
    - *Recorded.*
      - Part 15's "What it gives" read $`h^3\ge3`$ and $`h^4\ge5`$ off the
        fitted multiplicities. A fit to finitely many sums does not
        determine the eigenvalues, so those two bounds did not follow from
        the finite fields, even given good reduction. What the sums do give
        is $`h^2=1`$ (Lemma E), and $`h^4\ge5`$ is Lemma L's. Part 15 is
        corrected.
      - A bug in the models, found by review 25. Strict transforms were
        saturated in the ring of the final chart, which treated the
        variables of earlier charts as constants and dropped centres.
        - As run, GR-M gave the four-plane configuration 4 charts instead
          of 6, so it did not check that configuration fully.
        - Fixed. After the fix every model has normal crossings with the
          same primes, and the chart counts agree with the fan's.
      - Three errors in run 33's scripts, each fixed before any result
        was read:
        - Singular's `sat` returns the ideal, and GR-F's script first took
          its first generator only;
        - python-flint crashed on a mistaken call;
        - one script crashed while saving, after its checks had printed;
          after the saving step was fixed, the rerun printed the same
          output.
    - The test runs:
      - GR-E;
      - the chart counts against the fan's;
      - GR-M with its controls, and GR-F at two good points and the
        control (both with Singular);
      - Lemma E on sums computed in the test, at the point of Proposition N
        ($`\ell=5`$) and at one of run 27's ($`\ell=7`$, $`r=3`$), with the
        $`\eta=\tfrac12`$ control and a smaller $`r`$ at which the
        inequality does not hold.

18. *The dimensions at the integers do not depend on $`t/s`$.*

    **Proposition LT.** Let $`B=\{x\in\mathbb C:\ x(x+1)\ne0\}`$, $`s=1`$, $`t=x`$, $`\eta\in\mathbb Z`$ and $`p\in\mathbb C`$. The groups $`H^k(U_B(x),L)`$ are the fibres
    of a local system on $`B`$. So $`\dim H^k(U_B(x),L)`$ depends on $`p`$ modulo 1 and on $`k`$ only, for every $`x\in B`$, and in
    particular is the same at every spacelike square ($`x>0`$).

    *Proof.*
    1. Let $`X=\{w^2=16G\}\setminus\{z_1z_2z_3z_4=0\}`$ with the involution $`w\to-w`$, which fixes $`L_z`$ and has quotient $`T=\{z_1z_2z_3z_4\ne0\}`$. The $`(-1)`$-part of $`H^k(X,L_z)`$ is
       $`H^k(T,L_z\otimes j_!L_G)=H^k(U_B,L)`$ (Proposition M, step 1; $`\eta\in\mathbb Z`$). This holds for every $`p`$. For $`p\notin\mathbb Z`$ the $`(+1)`$-part $`H^k(T,L_z)`$ is zero and the whole
       of $`H^k(X,L_z)`$ is $`H^k(U_B,L)`$; for $`p\in\mathbb Z`$ it is not.
    2. Proposition GR, step 3, builds $`\tilde X\to\bar X`$ by blowing up the vertex $`\tilde P`$ and the strict transforms of four planes. It is written over a
       strictly henselian ring $`R`$ in which $`2st(s+t)`$ is a unit. Take the same centres over $`B`$.
       - $`\bar X_B\to B`$ is smooth and projective: the determinant of $`w^2-16G`$ is $`-16s^4t^4(s+t)^4`$ (and $`\det16G=+16s^4t^4(s+t)^4`$).
       - $`\tilde P`$ is a section, and the planes $`w=st\,Z_0-t\,Z_o-s\,Z_e`$ are defined over $`\mathbb Z[s,t]`$. So the centres are families over $`B`$.
       - At each $`x\in B`$ the fibre is the one treated in GR with $`R`$ replaced by $`\mathbb C`$. Every condition used there is a minor or a Jacobian
         $`\pm2^as^bt^c(s+t)^d`$, which is non-zero on $`B`$, and the local models are checked over $`\mathbb Z`$ or $`\mathbb Z[\tfrac12]`$ (GR-E, GR-M). $`\sqrt A`$ is $`s`$ or $`t`$.
         The one place where $`R`$ henselian is used, the diagonal form at the vertex, holds locally analytically over $`B`$.
       - The coordinates of each model, together with $`x`$, are local coordinates of $`\bar X_B`$. So $`\tilde X_B`$ is smooth, $`\tilde X_B\to B`$ is a proper submersion, and the total
         transform $`D`$ of $`E_0\cup\dots\cup E_4`$ is a divisor with normal crossings relative to $`B`$: every stratum of $`D`$ is submersive over $`B`$.
    3. By Ehresmann's theorem for such pairs (lift vector fields of $`B`$ to fields tangent to all strata, with a partition of unity; $`\tilde X_B\to B`$ is proper)
       $`(\tilde X_B,D)\to B`$ is locally trivial, and so is $`X_B=\tilde X_B\setminus D\to B`$.
    4. $`L_z`$ is the restriction to fibres of a rank-one local system on $`X_B`$: the one with monodromies $`e^{\pm2\pi ip}`$ of the nowhere-zero functions
       $`z_1,\dots,z_4`$ on $`X_B`$. So $`x\mapsto H^k(X(x),L_z)`$ is a local system on $`B`$. The involution acts on $`X_B`$ over
       $`B`$ and fixes $`L_z`$, so the $`(-1)`$-part is a sub-local system, with fibre $`H^k(U_B(x),L)`$ by step 1; and $`B`$ is connected. $`\blacksquare`$

    *What is not claimed.* That the pairs $`(U_B(x),L)`$ themselves are locally trivial. Steps 2 to 4 trivialise the double cover *with* $`w=0`$. The involution does not lift to $`\tilde X`$, and
    $`\{w=0\}`$ does not cross $`D`$ normally there. That would give constancy at every $`\eta`$, which is not shown.

    *A second route to the same resolution.* $`z_i=(x_\parallel-x_i)^2+r^2`$ maps $`(x_\parallel,r^2)\in\mathbb C^3\times\mathbb C`$ isomorphically onto $`\mathbb C^4`$ (Jacobian
    $`-2st(s+t)/y_4`$, a constant), and $`G=-\tfrac14st(s+t)\,r^2`$ (both exact, sympy). So $`U_B`$ is Lemma C's $`X/\iota`$ with one transverse direction fewer. The
    resolution of Lemma C commutes with the reflection of a transverse direction, and boundary divisors that do not contain the fixed locus meet it with
    normal crossings. This would use Lemma C's resolution, which is an orbifold. It is the likely way to local triviality of the pairs, and has not been carried out.

    *What follows* (each uses the result cited).
    - $`h^4=5`$ for **every** $`x\in B`$ at $`p=\pm\tfrac14,\pm\tfrac13`$, and for all but finitely many $`p`$ modulo 1. The exceptional set of $`p`$ is one finite set, the same for
      every $`x`$ (part 16 had it at $`t/s=3`$ and 2 only).
    - $`(h^2,h^3,h^4)=(1,3,5)`$ for every $`x\in B`$ at $`p=\pm\tfrac14,\pm\tfrac13`$ (Theorem P; part 17).
    - $`h^2=1`$ and $`h^4=h^3+2`$ for every $`x\in B`$ at $`p=k/N`$, $`N\in\{2,3,4,5,6,12\}`$, $`k`$ prime to $`N`$ (Lemma E at run 27's eight points).
    - Proposition T\* (the leading coefficient of the class identity) holds at every spacelike square for $`p=\pm\tfrac14,\pm\tfrac13`$ and for all but finitely many $`p`$ modulo 1.
      (It needs $`h^4=5`$, which is not known at $`N=2,5,6,12`$.)
    - The step from $`p`$ to $`-p`$: complex conjugation of $`L`$ at a real $`x`$, then the proposition. The computed points are $`(x,p)=(3,\tfrac14),(3,\tfrac13),(2,\tfrac13)`$.
    - For general $`s`$, $`t`$: $`z\to\lambda z`$ gives $`G(\lambda z;\lambda s,\lambda t)=\lambda^4G`$, so only $`x=t/s`$ matters.

    *What does not follow.* The dimension at the finitely many exceptional $`p`$, which are not known; $`h^2`$ and $`h^3`$ for general $`p`$ (either (1,3) or (0,2) where
    $`h^4=5`$); anything at the half-integers beyond Proposition K′. The value 5 still rests on one computer-algebra pipeline.

    *Checks* (criteria registered before each run).
    - *A test that can fail.* At $`\ell=7`$ and all five $`x\in\mathbb F_7\setminus\{0,-1\}`$, $`p=\tfrac13`$ and $`\tfrac16`$, the sum over $`\mathbb F_{343}`$ must exceed the bound that $`h^2=0`$ would impose
      (Lemma E). It does at all ten points, and the shape of part 15's fit is found with one $`\zeta`$ at each. The internal review repeated the shape at $`\ell=13`$ for $`x=1,\dots,11`$ with $`p=\tfrac13`$ and $`\tfrac5{12}`$; the control $`x=-1`$ fails, as it
      must. This tests $`h^2=1`$ and the shape of the sums, not $`h^3`$ or $`h^4`$ separately.
    - *The Euler characteristic, with a program not used before* (HomotopyContinuation.jl; `external/julia`). For generic exponents the number of critical points on $`U_B(x)`$ is $`h^4-h^3+h^2=3`$. It finds 3 at 16
      values of $`x`$, real of both signs and complex, and 1 at the control $`x=-1`$. That there are at least 3 is certified by interval arithmetic; that there are no more is numerical. This is a necessary condition only.

    Reviewed internally, with corrections: the first version claimed local triviality of the pairs, and Proposition T\* at values of $`p`$ where $`h^4=5`$ is not known.

*Ledger* (spacelike diagonals; GATE_6_GLOBAL section 7):

| Step | Where | Relative faces and their control | Status |
| --- | --- | --- | --- |
| $`\Sigma\to\Sigma_\sigma`$ (shrink) | position space, $`\varepsilon=0`$ | infinity, $`m=0`$ (none at the edges: the identity there); coarea sequences | Lemma H5′, Proposition H at $`\varepsilon=0`$; reviewed internally (H5′ once, the proposition twice), corrections applied |
| $`\Sigma_\sigma\to\Sigma_1`$ (null field) | position space, $`\varepsilon=0`$ | tubes around the edges (all $`t`$) and $`L_{12}`$, $`L_3`$, $`L_4`$ (near $`t=1`$), infinity, $`m=0`$; $`O(\delta\int G)+o(1)`$ along sequences | Lemma H5 (reviewed internally twice; an error in a bound it uses, (M) next to the closing edges, repaired by Lemma H2″ and confirmed by review 58), Proposition H at $`\varepsilon=0`$; as above |
| $`\Sigma_1\to K`$ (closing in $`\alpha`$) | one chain $`D_\delta`$ over $`B_\delta`$ for each $`\delta`$ (Lemma S) | relative faces $`(\Sigma_1-K)\vert_{B\setminus B_\delta}`$ of vanishing period, absolutely (Lemmas H4, S′) | Lemma S reviewed (arc bound corrected); Lemma S′ reviewed, with corrections |
| $`K\to`$ corner chains near the edges | tubes around the edge and the next edge | regularised circles; the corner chains carry the factors above | Propositions T′, T″, A′, A″; reviewed, with corrections. Proved for the reduced form; lifted to $`X'`$ by Lemma P, where A′ is an identity of integrals only |
| $`K\to`$ the rest | away from the tubes, one divisor at a time | the circle kept where it cannot be shrunk; the faces give the single pole | Propositions R, R′, Lemma M; reviewed, with corrections. Lifted by Lemma P; Lemma M and part 3 of R are identities of integrals only |
| near end $`=`$ tube over the geometric cycle | weighted chart | exact identification of coordinates | Proposition T‴ |
| far end: two corner tori | weighted charts at the next cusp | coordinates identified to leading order: $`a\propto b`$, $`d\propto bY`$, $`z=-x`$; with the orientation of the Lorentzian chain, degree $`-1`$ and residue sign $`-1`$, as at the near end | Proposition T⁗ and the check after it: $`\lvert\text{degree}\rvert=1`$ and the same sign of period at all four cusps |

*What is missing for condition 2 with spacelike diagonals* (after a third
internal review):

As a statement about classes, condition 2 is reduced to one hypothesis on
the tube families, (T) (part 13 of *The Baikov frame*, Theorem C). Without
(T), the leading coefficient of $`[\Sigma]`$ is fixed wherever
$`\dim H^4(0)=5`$; parts 16 and 18 prove that at every spacelike square for
$`p=\pm\tfrac14,\pm\tfrac13`$ and for all but finitely many $`p`$ modulo 1. The items below are for the
chain-level form.

1. *One chain from $`\Sigma_1`$ to $`K`$* (GATE_6_GLOBAL Lemma S). Run 41's review finds this covered, with
   $`K`$ built with Lemma B's keyholes throughout; what remains of this item is the complex base points of
   run 41's piece 3. In Lemma M's chart these are now Lemma Q′ (run 43). The $`\alpha`$-chart and part 1 of R
   and R′ are Lemma Q″ (run 45).
   - What is done: an identity of iterated integrals over one chain
     $`D_\delta`$. Its vertical faces carry the form identically zero, and
     the arcs are controlled after an exhaustion in $`|\alpha|`$. The arc
     estimate was corrected after review.
   - Now also done: $`K`$ is absolutely integrable as a chain, for
     keyholes whose circle is comparable to the distance to the nearest
     other zero (Lemma S′, reviewed internally, with corrections). Slice
     by slice, the keyhole's integral of $`|\Omega|`$ is at most a constant
     times the integral of Lemma H4's majorant over the slice of
     $`\Sigma_1`$.
   - Also new: in locally finite twisted homology of the complement
     $`X`$ ($`D=4+2\eta`$, extra dimensions radial), $`\Sigma`$,
     $`\Sigma_\sigma`$, $`\Sigma_1`$ and $`K+F_0`$ are one class, with $`F_0`$ a
     vertical chain over $`\beta=0`$ on which every holomorphic 5-form
     vanishes (GATE_6_GLOBAL, Theorem L; reviewed internally, two passes,
     with corrections). This is topological and needs none of the faces of
     Proposition H; it uses Proposition H (a) in $`D`$ dimensions. That is
     now written out: Lemmas H1 and H2 hold with $`\rho\to\rho+m^2`$, the
     frame weights in $`X-m^2`$ and the cusp balls in $`\mathbb R^{4+k}`$,
     with the four-dimensional constants. For $`m>0`$ the swept chains
     meet no cone for any $`t`$ (GATE_6_GLOBAL, after Theorem L; reviewed
     internally, with corrections; checked at 1 983 wrong-side points at
     60 digits, largest ratio $`2.8\times10^{-9}`$ against the bound 1).
   - Done since (run 41's review): the passage from this $`K`$ to the keyholes of A″, R and R′, and the
     quarter claim, as follows. Done since (run 43): complex base points in Lemma M's chart next to $`(3,4)`$, by Lemma Q′. Done since (run 45): explicit
     bounds in the $`\alpha`$-chart and in part 1 of R and R′, by Lemma Q″.
     - The passage from this $`K`$ to the keyholes of A″, R and R′ as one
       chain. At each real base point Lemma S′'s keyhole is homotopic to
       the fibre used downstream, away from the zeros (GATE_6_GLOBAL,
       Proposition P′; reviewed internally, with corrections). That fibre
       is R's keyhole outside the tubes and A″'s $`H`$ inside them, joined
       on the tube boundaries. The chain $`C_{\rm tube}`$ swept by those
       joins is now written for the edge piece $`0<\beta<1`$ (GATE_6_GLOBAL,
       Lemma A‴; reviewed internally, with corrections). Its joins are
       fixed in the fibre coordinates of the corner charts, so Lemma T2
       regularises it with one circle at each corner. The quarter claim of
       part 2 of R that it uses is proved at real base points (GATE_6_GLOBAL,
       Proposition P′'s checks; reviewed internally, with corrections), and
       at complex ones under three added conditions (Lemma Q; reviewed
       internally, with corrections). It needs $`R_y\ge R_xR_Y`$. The edge piece $`-T<\beta<0`$ is the first
       piece of the relabelled square, times $`T^\eta`$ (GATE_6_GLOBAL,
       Lemma O). It is checked slice by slice and for the joins around
       $`(4,1)`$; the other chain-level statements are inherited at
       $`T'=1/T`$, not checked there. Reviewed internally, with
       corrections;
     - The absolute integrability of those keyholes. It comes from their
       own dominating functions (Proposition F, step 3: R part 3 with the circle kept, R′, the T2 regions).
2. *A resolved space containing every row.* There is now one global
   space (GATE_6_CLOSURE section 3, "One global resolved space").
   - It is the blow-up of $`G(2,4)`$ along the strata of the octahedral
     configuration: six fixed points, twelve lines, a $`(1,1,2)`$ step on
     every line, eight planes.
   - It is smooth, with normal crossings for all six Plücker divisors.
   - It is invariant under $`S_4`$ and the real structure, and defined
     without chart choices once the order of the steps is fixed. So the
     flop at $`x_3`$ and the matching of edge refinements no longer arise.
   - It was reviewed internally, with an independent check in all 28
     charts. A first attempt failed its pre-set criterion; that is
     recorded.
   - What it does not include: the radial coordinate of $`D=4+2\eta`$;
     the blow-ups along $`L_3`$, $`L_4`$ (not $`T`$-invariant; the form
     vanishes there, Lemma N); and the lifts of the chains (item 4).
3. *Orientation.* Each compact torus has $`|\text{degree}|=1`$, and degree
   times residue sign is $`+1`$ at every end (both $`-1`$ with the
   orientation of the Lorentzian chain). So the four cusp units have the
   same sign of period. In $`H_4(U;\mathbb Z)\cong\mathbb Z`$ ($`U`$ the
   complement of the four cones), at $`\eta=0`$ and for single-valued
   $`F`$, the near-end compact chain is $`+1`$ times the tube over example
   36's cycle with example 36's own orientation (GATE_6_GLOBAL, "The sign
   relative to example 36"; reviewed internally, with a second route that
   does not use the chain conventions, and direct checks at the other
   cusps). For weights with branches the same holds as classes on the
   cover where $`\log z`$ is single-valued, at $`\eta=0`$ and at both ends
   of both edge pieces (both diagonals spacelike), for every weight
   holomorphic near the unit circle (GATE_6_GLOBAL, "Weights with
   branches").
4. **The lifts of the chains into the resolved space.** By Theorem L the
   lifts of $`\Sigma`$, $`\Sigma_\sigma`$, the two homotopies and $`\Sigma_1`$
   are not needed for the class identity, nor for the period equalities,
   which are identities of integrals.
   - *The lift is constructed* (GATE_6_GLOBAL, Lemma P; reviewed
     internally, with corrections). In $`X'=\{(x_0,m^2)\}`$ the transverse
     fibre over a frame-free reduced space $`Z`$ is a segment with weight
     $`c_\eta\sigma^{\eta-1/2}`$. The reduced forms are push-forwards along
     it, in every frame, and chains in $`Z`$ lift to locally finite chains
     in $`X'`$. Theorem L pushes down to $`X'`$, and $`\pi_*K`$ is the lift of
     the reduced keyhole chain.
   - *Conditional.* The target decomposition
     $`\pi_*(K+F_0)=\sum_c\tilde A_c+\tilde R+\partial W`$ follows if (i) the
     passage between the keyholes is a chain (item 1), and (ii) the steps
     proved only as integral identities are completed to chain identities.
     Those steps are A′, Lemma M, part 3 of R, the Cauchy steps at chart
     interfaces, and the faces they leave out (Lemma M's sweeps, the
     interface sweeps, the faces at $`\beta=0`$, $`F_0`$).
   - *Hypothesis (ii) holds apart from the tube boundaries*
     (GATE_6_GLOBAL, Lemma J and Proposition P′; reviewed internally, with
     corrections). Each integral-only step is a sweep holomorphic in its
     radial coordinate. Its side faces carry no holomorphic top form (Lemma
     J) and are kept in $`\tilde R`$ without cancelling, so $`\tilde R`$ is
     closed as a sum. Part 3 of R and A′ need no completion. A first draft
     concluded that Lemma P holds without (i) and (ii); the review rejected
     that, and the failure is recorded.
   - *Hypotheses (i) and (ii) for both edge pieces* (GATE_6_GLOBAL,
     Lemma A‴ and Lemma O), with the quarter claim of part 2 of R proved at
     real base points and at complex ones (Lemma Q). An earlier version placed the far corners of the
     piece $`-T<\beta<0`$ at $`x_1`$; they are at $`x_4`$, and its near end
     is at $`x_1`$.
   - *Still needed:*
     - for the tameness of $`\tilde R`$ at $`K`$'s ends: Lemma W and
       Proposition W (solid chains), and Lemma V and Proposition W′
       (faces, $`C_{\rm tube}`$, $`F_0`$), for $`-1<p<0`$, continued in $`p`$
       as $`\langle\operatorname{reg}K,\Omega\rangle=\int_{K'}\Omega`$
       (reviewed internally, with corrections). Six rows of W′ are argued
       rather than checked (the J2 faces among them). Corollary D
       (GATE_6_GLOBAL) gives the tameness of $`K`$ without them, on Lemma
       S′'s range, by deforming the exponents (Proposition D′), with the
       regularising cycle constructed in the relative form it needs
       (Proposition RB, through the real oriented blow-up). Each was
       reviewed internally, with corrections.
       $`F_0`$'s terms at $`I`$ are counted, and its corners with $`Y`$ near
       $`P_0`$, missing at first, are added. W′ also corrects Proposition
       W's action at $`Y`$ and gives the tube functions at $`I`$.
     - for weights other than $`z^p`$: Proposition F (GATE_6_GLOBAL;
       reviewed internally, with corrections). For the weights of
       GATE_6_BOUNDS Lemma 3 with a strip wider than $`2\pi+4e`$ plus
       Proposition H's margin, which include the benchmark weights and the
       three-loop weight, the decomposition holds as an identity of periods
       over the same chains. It is superposed, over two lines, from the
       period identities for $`z^p`$ continued in $`p`$. There is no class
       identity for those weights as such.
   - The avoidance conditions for the homotopy at the caps of item 7 are
     proved for small $`R_r`$ (Lemma T3, part 6; reviewed internally, with
     corrections).
   - *A first draft was corrected.* It stated the lift only for the disc
     centred at 0, which does not carry three of the chains. It also
     claimed the class identity unconditionally, and that the tameness of
     $`K`$ no longer arises. Both are recorded in GATE_6_GLOBAL.

   The older notes on this item:
   - A scaling argument suggests that $`\Sigma`$ lifts near a generic
     point of an edge. This is not proved.
   - Along $`\{u=0\}`$ on the divisor of $`L_{12}`$, the null field of
     $`\Sigma_1`$ is discontinuous where the form has a log pole.
5. **The cusp-cap estimate** of Proposition H at $`\varepsilon=0`$.
   *Written out* (GATE_6_GLOBAL, Lemmas H5″ and H7; reviewed internally
   twice, with corrections).
   - Lemma H5 alone does not suffice: next to $`L_{12}`$ the bound by one
     majorant for all $`t`$ diverges. The cusp caps need the time-dependent
     margin of Lemma H5″, and the pairing of the derivatives of $`h`$ with
     the components of $`\sigma V`$.
   - The bottom of the line tube needs that pairing out to the radius
     where only the cusp's frame is on. There the earlier bound of step 4
     was measured to grow.
   - The side of the line tube next to the cusps was argued only. It is
     now checked at $`x_2`$, on the review's exact local model: the
     singular part over $`t\in(1-\delta,1)`$ is far below $`\delta`$ times
     the integrand at the bottom time, and falls with $`\delta`$. A first
     run failed on round-off; that is recorded.
   - Two predictions in the checks failed (growth by a factor 12.6 against
     at most 10, and one from a wrong pairing). They are recorded; the
     growth is $`\log^2`$ in four dimensions, and the faces decay in $`D`$
     dimensions.
6. **The twisted local system on the divisors.** This now means: the
   local system on the exceptional divisors of $`X`$ (a $`\mathbb Z/2`$
   orbifold structure, as in Lemma N, and the twist in the extra
   dimensions); and non-resonance on a normal-crossings compactification
   of $`X`$.
   - *The non-resonance half is done* (GATE_6_GLOBAL, Lemma C; reviewed
     internally, with corrections). On the quadric that compactifies the
     $`D`$-dimensional space, the boundary has normal crossings except
     along the four edges and at one point at infinity. Blowing up the
     cusps and that point, then the edges with weights $`(1,1,1,2)`$,
     gives orbifold normal crossings; the checks are in Singular, chart by
     chart.
   - The exponents are $`-1\mp p`$ on the cones, $`2\eta-1`$ on $`u=0`$,
     $`-2\eta`$ at infinity, $`2\eta-1`$ over the cusps and the edges, and
     $`3-2\eta`$ over the point at infinity. So for $`p\notin\mathbb Z`$ and
     $`2\eta\notin\mathbb Z`$ locally finite and ordinary twisted homology
     agree, and the class of Theorem L has a unique regularisation.
   - *The local system along the lifts is done* (Lemma P, items 1 to 4):
     the transverse segment and the disc carry the monodromy of the
     reduced forms.
   - The tameness of $`K`$ (for its period), reduced to that of
     $`\tilde R`$ (item 4), is Proposition W for $`\tilde R`$'s solid
     chains and Proposition W′ for its faces, $`C_{\rm tube}`$ and $`F_0`$
     (six rows argued). Corollary D (GATE_6_GLOBAL) gives it directly,
     without the reduction:
     $`\langle\operatorname{reg}(K+F_0),\Omega\rangle=\int_K\Omega`$ on
     Lemma S′'s range.
   - The earlier note on this item: The global resolved space of
   GATE_6_CLOSURE omits the radial coordinate and the blow-ups along
   $`L_3`$, $`L_4`$, where the exponents include $`2\eta\mp2p`$. The exponents are
   non-integer ($`\eta`$, $`2\eta`$, and $`2\eta-1`$ on the divisor of
   $`L_{12}`$), and $`F`$ branches on that divisor, where $`z`$ is a
   coordinate. So faces there need regularisation, not only "period
   tends to 0".
7. **From the radius-$`R`$ tori to the tubes over $`C`$, with branches.**
   - At $`\eta=0`$ this is settled as a homology on the cover where
     $`\log z`$ is single-valued: there is one class, so it holds for
     every weight holomorphic near the unit circle (GATE_6_GLOBAL,
     "Weights with branches"; reviewed internally).
     - The near end was done first.
     - The far-end corner tori followed, once the lift was taken from the
       global cross-ratio ($`z\simeq-1/x`$ there). Two runs failed first:
       a wrong lift, then tori too large for the neighbourhood of the
       segment. Both failures are recorded.
     - The second edge piece is congruent to the first, by a proper
       rotation.
     - All of this is for both diagonals spacelike.
   - *At $`\eta\ne0`$* (GATE_6_GLOBAL, Lemma T3; reviewed internally, with
     corrections). On the divisor of the edge the weighted chart is exact:
     $`a`$ is a Möbius function of $`b`$ (or $`\beta`$) and $`z=-x`$ (or
     $`-1/x`$), not only to leading order. So, with an Apollonius circle in
     place of $`|b|=R_b`$, each corner chain is a tube over the geometric
     cycle in the resolved coordinates, closed in $`\sigma=0`$. Hence each
     $`\tilde A_c`$ is $`c_c`$ times that tube, modulo boundaries and chains
     whose periods have at most a simple pole, for weights holomorphic on a
     strip. Tubes joined by an equivariant homotopy that keeps its ends in
     $`\sigma=0`$ give the same.
   - Example 36's own tube is joined to such a tube at all three ends, the
     caps included (GATE_6_GLOBAL, Lemma T3, part 5; reviewed internally,
     with corrections).
     - It closes in $`\sigma=0`$ but not at $`\rho=0`$. At the caps a
       translation by $`\delta(a,d)=O(R_r^2)`$ comes first; it is exact
       and has no component normal to the reflection.
     - Then comes a straight homotopy in the resolved coordinates, landing
       on the tube with degree 2 (the fold).
     - The avoidance of the divisors and of $`\sigma=0`$, and $`L`$ in
       $`N`$, are proved for $`R_r`$ below some $`R_0`$ (GATE_6_GLOBAL,
       Lemma T3, part 6, with part 4 read in $`(\kappa,\sigma)`$ along the
       translation), and checked at samples. No explicit $`R_0`$ is given,
       and the conclusion does not need one: it is a statement about
       classes, any $`R_r<R_0`$ serves, and the class does not depend on
       $`R_r`$ there.
   - *Weights holomorphic only near the segment* (GATE_6_GLOBAL, Lemma T4;
     reviewed internally, with corrections).
     - On the closed bidisc $`L`$ stays within an explicit distance of the
       segment. That distance is $`O(\sqrt{R_Y})`$, and $`L`$ is on the
       segment where the chain meets the edge divisor.
     - So each corner's compact identity holds for these weights: the
       rectangle is $`c_c`$ times the tube, plus compact chains with one
       factor, plus a boundary. The join to example 36's tube holds too.
     - The closed chain $`\tilde A_c`$ is not covered, because its tails
       leave the segment. For such weights the global integral is not
       defined.
   - Not needed, and not given: an explicit $`R_0`$. It would tie the
     sampled checks at fixed $`R_r`$ to the proof.

An attempt to assemble the argument in locally finite homology (the
contour, the keyhole chain and the local propositions in one statement)
failed internal review. What survived is Theorem L; the failed claims are
recorded after it in GATE_6_GLOBAL. They were that items 4 and 6 are
superseded, and that the corner chains continue to $`\eta\ne0`$ by a
5-chain in $`U`$.

**So condition 2 with spacelike diagonals is not closed.** As a
statement about classes it holds for the leading coefficient where
$`\dim H^4(0)=5`$, without hypothesis (T) (part 13 of *The Baikov frame*,
Proposition T\*). In general it is reduced to (T) (Theorem C), which as
stated is not well posed at the near ends (part 13, item 5). In place:
- items 1, 2 and 3 as stated (item 1 for iterated integrals only);
- item 5;
- item 6 (Lemmas C and P);
- item 7 at $`\eta=0`$, and at $`\eta\ne0`$ for the tubes of the resolved
  coordinates (Lemma T3); for weights holomorphic only near the segment,
  as a compact identity at each corner (Lemma T4);
- item 4's lift (Lemma P);
- item 4's tameness of $`K`$ on Lemma S′'s range, continued in $`p`$
  (Corollary D with Propositions D′ and RB, GATE_6_GLOBAL); the earlier
  route's rows below are not needed for it;
- the weights of GATE_6_BOUNDS Lemma 3 with a strip wider than
  $`2\pi+4e`$ plus Proposition H's margin, as identities of periods over
  the same chains, superposed from powers (Proposition F);
- the quarter claim of part 2 of R at real and complex base points
  (Proposition P′'s checks, Lemma Q), which item 1's passage and item
  4's chain-level completion use (Lemma A‴, Lemma O).

Remaining, after the review of the assembled argument (run 41, below):
- the three pieces listed there. They have since been supplied (Proposition CH, GATE_6_CHAIN.md), for $`\tfrac14\le T\le4`$. What is left of
  condition 2 is at the end of this section;
- by the earlier route, in the tameness of $`\tilde R`$, six rows of Proposition W′ that are
  argued rather than checked. The periods do not need them (run 41, point A). They are: the J2 faces at the
  corner over $`x_3`$ and
  at $`E_{12}`$, part 1's lips at $`T_\infty`$, the J1 annuli at infinity,
  $`H\times E_{0+}`$ in $`Y`$'s zone and $`H\times E_{0-}`$ at $`T_4`$ (the
  solid chains are Proposition W).

**The assembled argument and its review (run 41).** The pieces above were put into one statement for $`z^p`$,
with the kind of each step (chain, class, identity of integrals), its range and the hypotheses that must match.
The setting:
- both diagonals spacelike, for squares with the certificate of GATE_6_CONTOUR;
- $`0<\eta<\tfrac12`$, $`p\notin\mathbb Z`$;
- the constants of Proposition H, and the radii of Lemmas A‴, M and Q.

The steps:
1. $`\Sigma`$, $`\Sigma_\sigma`$, $`\Sigma_1`$ and $`K+F_0`$ are one class in locally finite twisted homology
   (Theorem L). It has a unique regularisation (Lemma C). Its period $`P_\Sigma`$ is the meromorphic
   continuation of the dimensionally regularised Lorentzian integral: $`\int_\Sigma=\int_{\Sigma_1}`$ at
   $`\varepsilon=0`$ (Proposition H), $`=\int_K`$ (Lemma S, one chain; Lemma S′), and
   $`=\langle\operatorname{reg}(K+F_0),\Omega_p\rangle`$ (Corollary D, Propositions D′ and RB). This holds
   where Proposition H applies.
2. $`\int_K=\int_{K'}`$ (Proposition P′'s slice homotopies; $`K'`$ is integrable by Proposition F, step 3),
   $`=\sum_cP(\tilde A_c)+\int_{\tilde R}`$ (the reduced identities), with $`\int_{\tilde R}`$ at most a simple
   pole (Propositions R, R′, Lemma M).
3. Each corner chain is $`c_c`$ times a tube over the geometric cycle, modulo boundaries and chains with
   simple poles at most. Here $`c_c=c_{\lambda_1}c_{\lambda_2}`$ and $`c_\lambda=(e^{2\pi i\lambda}-1)^{-1}`$,
   with $`(\lambda_1,\lambda_2)=(\eta,\eta)`$ at the near ends and $`(2\eta,\eta)`$ at the far corners (Lemma
   T3). The tube is joined to example 36's own at all three ends of an edge piece, with degree times residue
   sign $`+1`$ (Lemma T3 part 5, Propositions T‴ and T⁗).
4. So the double pole of $`P_\Sigma`$ is the tubes'. In this normalisation it is $`-\pi^2i\cdot4M[F]/\eta^2`$
   (CUSP_LOCAL_MODEL Theorem 13.2), with weights $`1,\tfrac12,\tfrac12`$ for the near end and the two far
   corners (checked by the review's own script).

An internal review of the whole (run 41) decided six questions:
- *Corollary D replaces Proposition W′ for the periods.* Yes: W′ is used nowhere in the chain of equalities.
  W′ is still needed only for the formal hypotheses of the corollary after Proposition W and of Proposition F,
  and for a regularised period of each face of $`\tilde R`$, $`C_{\rm tube}`$ and $`F_0`$ separately, which
  condition 2 does not ask for.
- *The ranges.* They are compatible, with the order stated:
  - fix $`p\notin\mathbb Z`$;
  - at each real $`\eta`$, continue in $`p`$ alone, from Lemma S′'s range to
    $`-(1-\eta)<\operatorname{Re}p<1-\eta`$, which needs $`\eta<1+p`$ at fixed $`p\in(-1,0)`$;
  - then continue in $`\eta`$ on the punctured disc. The left side is holomorphic there (Proposition RB,
    property 4), the right side meromorphic at 0.
- *Complex base points outside Lemma Q.* They are needed, in Lemma M's chart next to $`(3,4)`$.
- *The step from $`\Sigma_1`$ to $`K`$.* Covered: Lemma S gives one chain, with the order of limits stated,
  provided $`K`$ is the same chain throughout, with Lemma B's keyholes. Three sentences of GATE_6_GLOBAL that
  still said "slice by slice" were stale, and are corrected.
- *The far ends and $`\eta\ne0`$.* Lemma T3 and item 7 are current. The amendment's (c), which said they were
  not done, was stale, and is corrected below. For the full integrand, Lemma T3 part 3 must be read with
  Proposition T′, not Theorem T.
- *The class statement on every form.* Condition 2 does not ask for it; Theorem C and Proposition T\* are
  another route.

**Verdict of run 41 (28 December 2026): not closed for $`z^p`$.** Three pieces were missing, none known to fail (all three have been supplied since; see the end of this section):
1. Lemma P's decomposition uses closed corner chains with tails. At the near ends these do not exist for the
   full integrand: their tails meet $`x_{04}^2=0`$ (part 13 of *The Baikov frame*, item 5; run 37). The
   decomposition must be restated with Proposition A″'s tube-local corner chains (Proposition T′'s square,
   T″'s rectangles, the rows with one circle), which are closed only together with the remainder, and
   Proposition F's step 2 re-derived from them.
2. The target must be stated as an identity of locally finite chains,
   $`\pi_*\Sigma=\sum_cc_c\,T_c+R+\partial W`$, with $`\int_R\Omega_p`$ having at most a simple pole. The
   tori are not twisted cycles for $`\eta\ne0`$, so $`[\Sigma]-\sum_cc_c[T_c]`$ is not defined there.
3. Avoidance at complex base points in Lemma M's chart next to $`(3,4)`$ ($`c\le c_1`$, $`|b|<R_x`$, a Lemma
   T2 sweep in complex $`b`$ that carries Lemma A‴'s joins) is stated only qualitatively. Lemma Q excludes
   that chart. Explicit bounds, proved as in Lemma Q, are needed; shrinking $`R_x`$ conflicts with no other
   condition.

With them the scope would be:
- both diagonals spacelike, with the certificate;
- $`0<\eta<\tfrac12`$, $`p\notin\mathbb Z`$, $`-(1-\eta)<\operatorname{Re}p<1-\eta`$;
- the pole statement at fixed $`p\in(-1,0)`$ as $`\eta\to0`$;
- resting on the certificate and on Singular's chart coverage for $`D_5`$, $`D_{10}`$ and $`D_{13}`$.

Proposition F's weights are not closed either. In addition, its hypothesis cites the corollary's assumption,
which its proof does not use. For those weights the remainder's simple pole comes from subtracting GATE_6_BOUNDS
Theorem M, so the double pole is an input there. Its scope needs $`h_0/w\le0.33`$ for $`\bar F^{(2)}`$ and the
three-loop weight.

The review also asked for further changes:
- fix $`\Omega_p`$ explicitly, with Lemma P's measure and the factor $`\tfrac12`$ from $`\operatorname{Re}m>0`$;
- rename one of the two constants called $`c_\eta`$;
- cite CUSP_LOCAL_MODEL 13.3 and 13.4 for the step from $`-i0`$ to $`\Sigma`$;
- give one complete admissible set of radii, or the order in which they are chosen.

These go with the restatement of piece 1.


**Runs 43 and 44, and reviews 44 and 42 (28 December 2026).** The three pieces of run 41, worked in order 3, 2, 1,
with criteria registered before each run and failures kept.

*Piece 3, closed at the admissible set.* Lemma Q′ (GATE_6_GLOBAL, after Lemma Q) gives explicit bounds in Lemma
M's chart next to $`(3,4)`$ at complex $`b`$. The part inside the tube rests on Lemma T4 part 1, corner 2. The checks:
- the identities, exactly;
- the conditions, in Arb (margins 0.155, $`q=0.346`$, 1.132);
- 200 000 sampled points;
- the end-to-end identity segment = circle$`/(e^{4\pi i\eta}-1)`$, with the moved lips included, to
  $`1.1\times10^{-15}`$.

Of the registered controls:
- one ($`R_x=0.4`$) did not fail, and so tests nothing;
- one ($`c_1=0.3`$) fails already at real $`b`$;
- one stopped on a guard instead of returning a number.

The internal review (review 44) found one error, the domination on the moved segment, now corrected. It found no
counterexample in $`2.4\times10^6`$ samples, and accepted the lemma.

*Pieces 1 and 2, as they stood then.* A restatement was drafted:
- Proposition CH (called "Proposition K" in these drafts), $`\pi_*\Sigma=\sum_cc_c\tilde T_c+R^\sharp+\partial W`$ as locally finite chains;
- T′'s compact square and T″'s rectangles in place of the corner chains with tails;
- Lemma T2 written as the chain identity $`(0,R]=c_\lambda S_R-\partial(c_\lambda D_R)`$;
- Proposition F's step 2 re-derived from these.

Review 44 found the form right, and four errors in the proof:
1. The outer use of Lemma T2 was applied to one joined fibre. The fibre is local to each chart (the $`b`$-,
   $`\lambda`$-, $`\alpha`$- and $`c`$-charts at a far end; the $`\beta`$- and $`\rho`$-regions at a near end), and must be
   regularised chart by chart, with the side faces at the interfaces kept as chains of Lemma J. At the near end
   this holds only with the angle averaged.
2. The list of chains in $`R^\sharp`$ counted the regions outside the tubes at the ends twice, and quoted Lemma P's
   $`\tilde R`$, which was defined relative to the corner chains with tails.
3. A rule for the far radii ($`R_b\le0.3`$, $`R_Y\le0.05\min(1,T)`$) had been taken from a guard in
   `far_end_corner`. At its extreme the proved bounds exceed 1, and Lemma T4's corner-2 bound is infinite. It is
   not a counterexample, but the rule is unproved, and explicit conditions are needed.
4. The holomorphy of the outer sweep needs, besides Lemmas Q and Q′, the bounds of T′ and of Lemma T4 part 1
   inside the tubes (explicit, and valid for $`|x|\le1`$), and explicit bounds in the $`\alpha`$-chart at complex
   $`\alpha`$ and in part 1 of R and R′. Those two are stated only qualitatively in the text, which is the same kind of
   gap as piece 3. Numerically they have room.

One admissible set of radii at $`T=1.7`$ was checked against every condition the code evaluates:
$`R=0.05`$, $`R_b=0.1`$, $`R_Y=0.02`$, $`\tilde R=0.02`$, $`R_y=R_bR_Y`$, $`c_1=0.05`$, $`Y_{\max}=0.5`$, $`A_1=1.2`$,
$`A_3=2.2`$, $`R_x=0.1`$. The largest bound is 0.61 < 1. Two of the conditions hold with equality, and a constant
$`R_y=0.02`$ along the edge fails (2.39).

*Run 44, a consistency check.* For 21 cases ($`p\in\{-0.7,-0.3,0.2,0.45,0.8,0.3+0.4i,-0.5-0.3i\}`$,
$`T\in\{0.6,1.7,4\}`$, $`\eta`$ from 0.1 to 0.005), the edge piece minus the three tube-local corner terms has
at most a simple pole: the registered statistic is 0.50 to 0.54, against 0.5 predicted. Negative controls with the
far corners weighted 1, with one far corner dropped, or with the near end weighted $`\tfrac12`$ all fail as
required (statistic 1.98 to 2.02). Review 44 points out what this means:
- the test is equivalent to the double-pole coefficient already proved (CUSP_LOCAL_MODEL Theorem 13.2, with T′,
  T″ and T4);
- it uses no chain of $`R^\sharp`$, so it is no evidence for pieces 1 and 2;
- it confirms that coefficient on 20 new cases, to about $`10^{-7}`$ by the review's fits;
- one registered criterion, F3, was vacuous: its statistic ignores constant shifts. That is a design error, and is
  kept.

A test that could see pieces 1 and 2 is the identity at fixed $`\eta`$, the edge piece against the corner tori plus
every piece of $`R^\sharp`$ computed separately.

*At that point* piece 3 was done, and pieces 1 and 2 had a reviewed draft with errors to correct (below). Nothing had failed.

**Runs 45 and 46, and review 45 (28 December 2026).** Item 4 of review 44, and a test of item 1.
- *Run 45: Lemma Q″* (GATE_6_GLOBAL, after Lemma Q′). It gives explicit bounds at complex radial values in the
  $`\alpha`$-chart of R part 2 and in part 1 of R and R′. At the admissible set:
  - $`|x_{04}^2/\alpha|\ge0.868`$;
  - the far propagator within $`\delta_Q=0.524`$ of $`1+u_3`$, relative to $`1+|u_3|`$;
  - the weight's argument within 0.304 and 0.677 of its value at the radial origin.

  The checks: the identities exactly; the conditions in Arb; $`7.7\times10^5`$ and $`2\times10^6`$ sampled points;
  two controls, which fail as required. Internal review 45 accepted the lemma with changes, all made, with no MUST
  item. It recomputed the margins at 200 bits and found no violation under optimisation at $`T=0.6`$, 1.7 and 4.

  Two consequences correct earlier text:
  - Proposition R′ part 2 gave the excursion of $`\operatorname{Im}L`$ as 0.39. That was a measured value, and the
    review's optimisation reaches 0.4005. The proved bound is 0.677.
  - The distance to the zero of $`x_{04}^2`$ in part 1 is at least 0.312, in place of "$`1-O(R+\sqrt{R\nu_1})`$".

  With Lemmas Q, Q′ and Q″, and T′ and Lemma T4 part 1 inside the tubes, every complex base point of the outer
  stage now has explicit bounds at the admissible set.
- *Run 46: the outer stage of Lemma T2, chart by chart.* The test ran on the full chart regions at the admissible
  set: the $`b`$- and $`\lambda`$-charts with their lips' moving ends, the $`\alpha`$-chart's own region, and the two
  charts of part 1. In each it compared the integral over the segment of the radial coordinate with the circle
  term $`c_\lambda\oint`$. Criteria were fixed before the run.
  - All 40 cases ($`p\in\{-0.7,-0.3,0.2,0.45\}`$, $`\eta\in\{0.3,0.15\}`$) agree to $`1.1\times10^{-15}`$ or better,
    against $`10^{-8}`$.
  - Two controls fail in every case, as required: the $`\alpha`$-chart with $`A_3=1.05A_1`$ and radius 0.6, and the
    $`b`$-chart with radius 0.6 (differences 0.017 to 0.66).

  So the integrand of each chart is holomorphic at every node of its fibre on the whole closed disc, the branches
  and the moving ends included. The test does not see the bookkeeping of $`R^\sharp`$, the interface faces (on
  which the form vanishes), or the gluing of the angle at the near end.
- *Run 47 and review 47: the restatement revised (now Proposition CH).* The revision applies
  Lemma T2 region by region and keeps the interface faces. It lists the remainder $`R^\sharp`$ row by row, each row
  of one of three kinds (one circle with a factor $`c_\lambda`$; no circle; a chain on which the form vanishes). It
  replaces the old guard on the radii, which was never proved, by the hypotheses of the lemmas it uses.
  - The radius conditions are certified in Arb at the admissible set at $`T=1.7`$, and at sets for $`T=0.6`$ and
    $`T=4`$. Review 47 reproduced every margin in a second interval arithmetic. The run as registered failed on an
    enclosure defect (a NaN where an interval overhung zero) and is kept; the certified values are from corrected
    runs, labelled post hoc.
  - A control with the old guard ($`R_b=0.3`$, $`R_Y=0.05`$) breaks several of the lemmas' conditions, so that guard
    was not sufficient. A sharp control flips exactly one condition across its threshold.
  - Review 47 accepted the approach and found the revision not yet a proof:
    - a row with non-zero integral was missing: the arcs of the tube around $`(3,4)`$ at the second far corner,
      about 9.5% of the product term;
    - the torus of Lemma T3 would leave a one-factor chain; the torus must be the product of the two circles;
    - two rows overlapped when $`R_x<R_b`$;
    - some faces were missing or of the wrong kind;
    - hypotheses were missing from the conditions;
    - the dominations needed for the one-circle chains were not stated.

    None of this changes the double pole. A further revision addresses every item; it needs a fresh review.
  - The decisive test was the identity at fixed $`\eta`$ with every row computed separately, which would have
    caught the missing row. It is run 48b below: it passed, after a failed first run (run 48) that was kept.

**Review 48, run 48 and run 48b (29 December 2026): the test at fixed $`\eta`$ of every row.**
- *Review 48 (internal) of the further revision.* Accepted with changes; not a proof.
  - It reproduced the radius margins at all three sets in a second interval arithmetic. It also certified two
    conditions not checked before: $`R_x^2R_Y/5\le\nu_1/4`$ (margin 0.125), and that the tube zones are disjoint
    (separations 0.035 to 0.057).
  - Its changes are applied. It left three blockers (review 49, below, takes them further):
    - the absolute integrability of $`K'`$ (Lemma A‴ item 5, Proposition P′);
    - the orientations and signs of the rows are not yet written in the statement (the test below fixes the signed
      value of each row, up to the arc and join pairs and the chains on which the form vanishes);
    - Proposition F's condition on $`\int|z|^{\pm\sigma}|\Omega|`$ is omitted.
- *The test.* The criteria were registered before the run.
  - At fixed $`\eta`$, each row of the remainder table is computed separately:
    - near: N0 to N4;
    - middle: M0, M1, M2;
    - far: F0, F1, F3 (the $`b`$-, $`\lambda`$- and $`\alpha`$-charts), F4, F5, F5b;
    - the tube around $`(3,4)`$: E0, E1;
    - the rest: X0.

    This makes 24 rows, counting the arcs (B) and joins (J) of each tube separately. Each row with a circle is
    computed twice: as a real chain, and in its circle form (Lemma T2 row by row).
  - The sum $`S`$ is compared with the edge piece $`E=A(p;T)/\kappa`$ (`cusp_local.edge_piece_one_dim`). The
    comparison is made before the regulator limit.
  - Setting: the admissible set at $`T=1.7`$, with four cases $`(p,\eta)`$: $`(-0.3,0.3)`$, $`(0.2,0.3)`$,
    $`(-0.3,0.15)`$ and $`(0.45,0.3)`$.
  - To pass, $`|S-E|/|E|\le10^{-6}`$ must hold for both sums, with an error estimate from a refined level below
    $`10^{-7}`$.
  - Two controls:
    - C1 drops F5b, the row review 47 found missing. It must move $`S`$ by at least $`10^{-3}`$.
    - C2 counts F1 twice.
- *Run 48: failed at level 0, and kept.*
  - $`S-E`$ is $`+0.8\times10^{-4}`$ to $`+2.8\times10^{-4}`$ relative in all four cases.
  - The refined level was not run, so run 48 has no verdict.
  - Diagnosis, post hoc:
    - $`E`$ agrees with the cube integral `edge_piece` to $`2\times10^{-13}`$.
    - The $`\alpha`$-line integral over all $`\beta`$, computed without the row code, agrees with $`E`$ to
      $`9\times10^{-6}`$. It also agrees with the rows in the near and middle regions.
    - The excess is in one row, X0's far part. Its integrand in $`b`$ has kinks at $`b=R_x/A_3`$ and
      $`R_x/A_1`$, where its region boundaries switch. (At a third switch, $`R_x/(A_1A_3)`$, review 49 found no
      detectable kink.) The run's radial rule put 6 Gauss nodes across all of them.
    - With panels aligned to the kinks the row is 0.3824356 instead of 0.3971965. The difference is the whole
      excess in case 0.
- *Run 48b: passed.* It was registered after that diagnosis and before running.
  - Unchanged: the rows (the code is byte for byte the same, checked by hash), the radii, cases, sums, controls
    and tolerance.
  - Changed:
    - the rules for the integral over the base in three groups of rows, those where that integral has no circle
      form: X0's far part; X0 inside, with E0 and E1 there; and the middle group (M0, M1, M2, and E0 and E1
      there). That is 9 of the 24 rows. M0 and E0 have a circle, but only in the inner variable. Only X0's far
      part had been diagnosed as wrong; the other two groups were refined as a precaution;
    - the refined level: every Gauss rule with 1.5 times the nodes. Run 48 registered twice the nodes; the change
      was made for cost, before running.

  | $`(p,\eta)`$ | $`E`$ | $`\lvert S-E\rvert/\lvert E\rvert`$ (both sums) | error estimate | C1 | C2 |
  | --- | --- | --- | --- | --- | --- |
  | $`(-0.3,0.3)`$ | $`97.859981684849\,i`$ | $`7.1\times10^{-11}`$ | $`2.3\times10^{-9}`$ | $`2.0\times10^{-3}`$ | $`7.1\times10^{-11}`$ |
  | $`(0.2,0.3)`$ | $`126.724075435999\,i`$ | $`7.7\times10^{-11}`$ | $`2.6\times10^{-9}`$ | $`2.1\times10^{-3}`$ | $`7.7\times10^{-11}`$ |
  | $`(-0.3,0.15)`$ | $`439.044650349319\,i`$ | $`9.0\times10^{-12}`$ | $`1.5\times10^{-9}`$ | $`3.4\times10^{-3}`$ | $`9.0\times10^{-12}`$ |
  | $`(0.45,0.3)`$ | $`109.940287705401\,i`$ | $`2.1\times10^{-9}`$ | $`3.9\times10^{-9}`$ | $`4.2\times10^{-3}`$ | $`2.3\times10^{-9}`$ |

  - The two forms of each row agree to $`4\times10^{-16}`$ relative to $`E`$ or better.
  - C1 moves $`S`$ by $`2\times10^{-3}`$ to $`4\times10^{-3}`$, so the test sees a missing row of the kind review 47
    found.
  - C2 has no power. The arcs and joins of each tube cancel (F1B + F1J is $`2\times10^{-10}`$ or smaller). This was
    found before the run and noted in the registration.
  - Post hoc: at $`p=0.45`$ the four arc–join pairs fail to cancel by $`2.3\times10^{-7}`$ in all, almost the
    whole of $`S-E`$ there. The cause is a fixed cut in the join rule at $`|1-s|=10^{-14}`$, which more nodes do not
    move (review 49). So the error estimate does not see it, and is not a bound. That the summed estimate exceeds the
    deviation is a coincidence. The verdict is unaffected: the deviation is far below $`10^{-6}`$.
- *What this shows.* At four cases at the admissible set at $`T=1.7`$, $`\pi_*\Sigma=\sum_cc_c\tilde T_c+R^\sharp+\partial W`$
  holds as an identity of integrals at fixed $`\eta`$, before the regulator limit, to $`2.2\times10^{-9}`$ relative
  or better.
  - Every remainder row is computed separately, and the circle forms of Lemma T2 are confirmed row by row. The two
    sums are not two tests of the tiling: both forms of a row use the same fibre code.
  - It is a numerical test, not a proof. It does not supply the three blockers above, the global identity of
    classes, or the bounds at other radii.
  - Run 48b's criteria were written after run 48's failure was diagnosed. The change is confined to the
    quadrature over the base in the three groups above (9 of the 24 rows). The corrected value of X0's far part
    was known for case 0 before run 48b was registered, so case 0 was not blind for that row; cases 1 to 3 were.
  - The proposition stayed outside this repository until its blockers were closed and it had had a further
    review (reviews 54 to 56, below).
- *Review 49 (internal, 30 December 2026), on runs 48 and 48b and on new text for the three blockers.*
  - It confirmed run 48b's pass. It rebuilt the rules from the registration, reproduced every deviation from the
    stored values, and recomputed $`E`$ at 40 digits. It found no route from $`E`$ into the rows and no sign of tuning:
    correcting X0's far part alone would have passed all four cases, at $`1.3\times10^{-7}`$ or better.
  - It recomputed X0's far part with two rules of its own: 0.38243560, as in run 48b.
  - It accepted the new text with changes, now made. None of it is proved, and the corrected text has not been
    reviewed again:
    - *Integrability of $`K'`$.* Outside the tubes the rows' bounds apply. Inside them $`K'`$ differs from the rows by
      boundaries, so it needs its own bound, now written: at most $`Cd^{\eta-1}\,dd\,|dx|`$ with $`d=y(1-x)`$.
    - *Orientations and signs.* They are written for both edge pieces; Lemma O's relabelling keeps the
      orientation of $`\Sigma`$ (its Jacobian, $`+T^{-2}`$, was checked exactly). As the remainder table writes its chains,
      some run with $`\Sigma`$ and some against it. The first draft gave all of them multiplicity 1, which was wrong; a
      separate self-check found this, not the review. The run's code carries the right signs.
    - *Proposition F's condition.* It reduces to the bounds already needed for $`z^p`$, taken at $`p=\pm\sigma`$.
    - *Where a tube boundary meets $`x_{03}^2=0`$.* The chain in the statement keeps a circle there and its integrand is
      bounded. The chain the run integrated has no circle there, and its integrand is unbounded but integrable.
- *What was still to do for pieces 1 and 2* after review 49 has been done: the tiling and the bounds of the rows (reviews 50 and 51, below), the
  lift in the inner stage and the list of chains on which the form vanishes, with signs (reviews 54 to 56, below).
- *The tiling* (30 December 2026; a drafted proof, accepted with changes by review 50). That the rows cover the chain exactly once now has a
  written argument. Each row's region comes from splitting on one real condition at a time, and the overlaps that
  could remain are excluded by the conditions on the radii.
  - It uses one condition that had not been stated: $`\sqrt{c_1}<\sqrt{T/(T+1)}`$. It holds at the three certified sets of
    radii. Lemma M's fourth condition was meant to contain it, and now does (review 50).
  - A test with criteria fixed in advance coded each row's region from the table's wording. At each of the three
    sets, about $`10^7`$ points of the chain all lie in exactly one row. Four controls, each breaking one condition,
    were caught. The last remainder row is defined as what the others leave, so the test cannot see a gap that it
    fills.
- *Review 50 (internal, 30 December 2026), on the tiling, the signs and the text corrected after review 49.* It rejected
  nothing and accepted each part, all but one with changes. Two of the changes are necessary:
  - *Lemma M's fourth condition* was written as a square, so it also allowed $`c_1`$ far too large. The review found
    radii that met every stated condition and for which the tiling fails. The condition is now stated without the
    square, and Lemma Q′ says $`\sqrt{c_1}<\sqrt{T/(T+1)}`$. No set of radii used here is affected.
    The check of inputs in `twisted_cycle.near_34_region` had the same fault. At $`T=0.01`$ it accepted a window up to
    $`c=0.3`$, where the segment and the circle disagree. It now rejects that window, and a test covers it.
  - *A decay rate in Proposition R part 3 was wrong*: $`u_3^{-4}`$ for every $`\beta`$. For $`\beta\to0`$ it is only
    $`u_3^{-2}`$ up to $`u_3\sim\rho/\beta`$. The corrected bound is still integrable, so the conclusion stands. Review 48
    had found the same slip in part 1's second region, where only the draft had been corrected.
  - Its own tiling test, with every region given positively, passed in both directions at the three certified sets
    and at 300 random ones. So the last remainder row hides no gap. Its first run reported failures that came from
    its own generator of points; the criteria were not changed.
  - It confirmed every sign in the table by exact Jacobians, and asked that the order of the joins' coordinates be
    stated.
  - *A limit of runs 48 and 48b.* Where a tube boundary crosses the circle of the keyhole, the run's chain and the
    chain in the statement share out the join and the keyhole differently. In one test slice the join's integral
    differs by 8.6 per cent. So the run's separate values for a join row and its neighbouring keyhole row are not
    those of the rows as stated; only their sum is. The totals of run 48b are not affected.
- *The bounds of the rows, and review 51 (internal, 30 December 2026).* Every row of the remainder now has a written
  bound on its density, uniform in the regulator, at real base points and on the discs of the outer stage. The review
  re-derived each inequality, tested the densities from the propagators and accepted the bounds with changes. It
  found nothing false in the conclusions. Two changes were necessary:
  - *The radii had been certified for one edge piece only.* The other piece is the same with $`T`$ replaced by $`1/T`$
    (Lemma O), and needs its own radii there. The set for $`T=1.7`$ fails at $`1/1.7`$, on one condition; the set for $`T=4`$
    fails at $`1/4`$ on nine. All conditions are now certified in Arb at $`T`$ and at $`1/T`$ for the three squares (run 47e,
    post hoc; the set at $`1/4`$ came from the review's own search). The tests of the tiling and of the bounds were
    repeated at the three new pairs with unchanged criteria.
  - *Five entries of the table of bounds were wrong as stated*, because they put the inner radial power into a factor that
    must be integrable uniformly in $`\eta`$. The conclusion does not use them in that form.
  - One claim used in a chart does not follow from the stated conditions: the review gives radii, certified in Arb, that
    satisfy all of them and break it. The condition it needs is added, and holds at all six sets.
  - One of the repeated tests failed, at two of the three new pairs, and is kept. The cause is scatter in the sampling: the
    review's follow-up computed the supremum without random points, and it does not grow.
  - The bound on the phase in two charts has no control that it could fail, so it rests on its proof.
  - The follow-up (review 51b) asked for no further necessary change. It notes that run 48b, the only sum of the rows, was made
    at $`T=1.7`$ for the edge piece $`0<\beta<1`$ only; the other piece has certified radii and tested bounds, but no such sum.
- *The same fix in `edge_12_region`* (done, 30 December 2026). Its earlier rules missed the power-law ends of the
  fibre. The default is now run 48's corrected rule; the earlier one is kept as `rule="smoothstep"`.
  - The check was registered before running: $`p=-0.3,0.2,0.45`$ at $`\eta=0.3`$, $`T=1.7`$, both charts, with
    the tube of radius $`0.02`$ in $`\nu`$ of the test above. In all six cases the new rule at 24 and 48 nodes agrees
    to $`4\times10^{-13}`$ or better, against a tolerance of $`10^{-10}`$, and it reproduces run 48's copy to $`5\times10^{-16}`$.
  - The earlier rule at 24 nodes is off by up to $`1.4\times10^{-6}`$ (the $`\beta`$ chart at $`p=0.45`$; $`5\times10^{-7}`$ or
    less in the $`\rho`$ chart). Runs 48 and 48b did not use it.

**Proposition CH and what is left of condition 2 (reviews 54 to 57, 31 December 2026).** The restatement is complete and is on its own page,
[GATE_6_CHAIN](GATE_6_CHAIN.md), with its Lemmas K1 (tiling), K2 (bounds), K3 (chains on which the form vanishes), K4 (lifts) and K5 (integrability of $`K'`$).
- *Review 54* found three faces missing from the list of chains on which the form vanishes. They were added, and a test of completeness was written that fails without them.
- *Review 55* read the assembled text and accepted it with four necessary changes. None altered an integral, a radius or a sign that had been stated:
  - the remainder was defined twice, and the two definitions differed by chains on which the form vanishes;
  - the faces over $`\beta=0`$ had no sign;
  - the lemma on lifts did not cover one chart, where its conclusion holds for a slightly different reason;
  - the list of results it depends on was incomplete. One of them, Proposition H, contained a constant that had only been estimated. It now has a proved lower bound (Lemma H2′).
- *Review 56* read the corrected text and Lemma H2′. It accepted both once two leftover pointers and one status sentence were corrected, which they are. It also found that the certificate module would have passed over an undefined value
  without a word. It now stops with an error; no such value occurs at the certified squares.
- *Review 57* examined the step from the three squares $`T=0.6`$, 1.7 and 4 to every $`T`$ from $`\tfrac14`$ to 4, and accepted it with changes: the order in which the parameters of Proposition H are chosen, missing conditions in the list, and one bound on
  $`r_{\max}`$ that Lemma Q″ uses. It also found an error in the step at $`\varepsilon=0`$ (GATE_6_GLOBAL, the right side of (M) beyond $`x_3`$ and $`x_4`$). That is repaired by Lemma H2″; Proposition CH does not use it.
- *Review 58*, by a reviewer who had no part in the repair, confirmed Lemma H2″ and its uses, with changes of wording. It could not tell from its inputs whether Proposition CH uses the repaired step.
  A check of what CH cites shows that it does not. Its list of dependencies had left out Proposition H (b), which the statement on the double pole uses; it is now listed.
- *The status:* proved for every square with $`\tfrac14\le T\le4`$, $`z^p`$ and both diagonals spacelike, conditional on the internally reviewed results that page lists. No specialist has read it.
- *What it does not give.* Condition 2 as stated stays open:
  - the amendment's items below have to be met by this chain. The order of the limits, item (b), is now written out for $`\operatorname{Re}p=0`$, with $`F=1`$ included as a statement about integrals (GATE_6_CHAIN, Proposition OL; review 59 accepted it with changes, which are made);
    for $`\operatorname{Re}p\ne0`$ it is run 41's order, with the continuation in $`p`$ first. Items (a), (c) and (d) are written out there too (review 61), and Lemma K6 gives the boundary data of the tori and of the remainder's rows of kinds (a1) and (a0); those of its chains of kind (b) and of the contour itself are missing;
  - condition 2 asks for the resolved complement and its relative data. Proposition CH is an identity of locally finite chains there, with a remainder that is not closed, so it says nothing about classes for $`\eta\ne0`$;
  - squares outside $`\tfrac14\le T\le4`$, a timelike diagonal and other weights are not covered.
- *Runs 48c and 48d: the rows of the second edge piece, summed at $`T=1.7`$.* Run 48c finished undecided by its registered rule. The auxiliary circle of one row had been left at its place for $`T=1.7`$; at $`T'=1/T`$ it cuts through the disc it should enclose,
  so the row's circle form was not a deformation of its real form (review 56). Run 48d was registered with that circle moved and that row recomputed, everything else taken from run 48c. It passed:
  $`8\times10^{-11}`$ relative at two parameter pairs, error estimates below $`10^{-9}`$. Putting run 48c's row back restores its deviations of $`7.9\times10^{-6}`$ and $`4.5\times10^{-5}`$. The proof does not use these runs.

*The certificates in a second interval engine (items A and C of the research plan; review 42).* Every box of the
contour certificate, of the phase bound and of the scaled and graded covers was evaluated again with Arb in place of
`mpmath.iv` (`arb_interval`). Every condition holds, the decisions agree, and the reported numbers agree to the last
place of a double. This checks the interval arithmetic, not the formulas, which the two engines share
(GATE_6_CONTOUR section 9, GATE_6_PHASE section 7).


A check that can fail was added at the push-forward level. For a weight
with poles, the Lorentzian collinear coefficient differs from the
unit-circle mean by the residues in two quarter strips (CUSP_LOCAL_MODEL
section 12).

- Those residues change the double pole. So they are not in $`[R]`$, which
  has at most simple poles.
- They are an extra class among the leading terms: in the $`L`$-plane, a
  small circle around each such pole, with the sign of its quarter strip.
- So for such weights the identity above fails. The surviving class is
  identified at the push-forward level, though not yet as a chain.
- For weights holomorphic on the strip $`|\operatorname{Im}\log z|<\pi`$,
  which includes the physical ones, there is no such class.

### Five points (scoping; nothing computed)

*Local statements, which should carry over.* Each depends only on the two
edges at a cusp and on the weight near them:
- the cusp-local model;
- the edge statement, $`-2\pi i\,M[F]`$ on the segment;
- the weights and their selection by the real structure;
- the identification of the compact chains at the ends of an edge piece
  with tubes over the geometric cycle (Propositions T‴, T⁗).

*Global statements, which do not.* Each uses the geometry of the square:
- the contour and its certificate (GATE_6_CONTOUR);
- Proposition H;
- the split of the integrand into two edge pieces by the slab;
- the timelike analysis.

*The weight.* At five points the insertion function depends on several
cross-ratios. Near an edge it becomes a function of that edge's variable
$`z`$ and of the position along the edge. The double pole needs its limit
at the cusps. Universality of $`\Gamma_{\rm cusp}`$ suggests that limit is
the four-point function, cusp by cusp. That is the content of a real test.
- *A first test that could fail.* Take the two-loop five-point function
  (Chicherin and Henn, arXiv:2204.00329; three loops in arXiv:2512.17881)
  in the collinear limit of one edge. Compare its edge jump with
  $`-2\pi i\,M[\bar F^{(1)}]`$, and the double pole with five cusp units.
- *Why it comes second.* The main claim is four-point, so this follows the
  four-point chain-level identity.

*Amendment, adopted on 6 December 2026, before condition 2 is decided.
It changes which routes may close the gate, not what closing requires.
The gate is still open.*

**Why.** Condition 1 prescribes one way to obtain the regulated comparison:
the capped lift in Feynman parameters, through the rim collisions
(sections 2 to 5). Condition 2 states what has to be proved. The
position-space route (GATE_6_GLOBAL section 7) is a second way to prove
condition 2. It reaches the tube over the geometric cycle of example 36
without the capped lift.

**The amendment.** If condition 2 is proved by some comparison chain, the
gate is closed, provided the analytic standards of condition 1 are met
*for that chain*:
- (a) one fixed regulator and prescription for both cycles;
- (b) every cutoff and every face controlled, with the order of the
  limits stated and each interchange justified;
- (c) the cycle reached identified with the geometric cycle of example 36,
  with the same sign of period at every cusp and the normalisation of
  section 1, fixed by $`F=1`$. The sign of the form relative to example
  36's own form must be determined as well; otherwise this check is
  vacuous;
- (d) the reviews that the rest of the work has had.

So the requirements of condition 1 are transferred, not dropped. Only its
particular construction, the capped lift, becomes one of two routes.

**What would not be acceptable:**
- dropping any of (a) to (c);
- comparing with a cycle other than that of example 36;
- choosing the criterion after seeing which route works. That is why it is
  written down now, before the ledger above is closed.

**For the position-space route:**
- (a) is dimensional regularisation, with the $`-i0`$ removed as chains
  (Proposition H at $`\varepsilon=0`$). Review 57 found an error in that step, repaired by Lemma H2″; review 58, by a reviewer
  who had no part in the repair, confirmed it;
- (b) is the ledger above. Item 1 holds as integrals over one chain (Lemmas S and S′). Proposition W′'s six
  argued rows are not needed for the periods (Corollary D, Proposition F; run 41). The three pieces of run 41 are
  supplied: the third by Lemma Q′, the first two by Proposition CH, for $`\tfrac14\le T\le4`$. All limits in order, for $`\operatorname{Re}p=0`$: Proposition OL (GATE_6_CHAIN);
- (c) is Propositions T‴ and T⁗ and the orientation check after them:
  each cusp unit covers the tube once, with the same sign of period at
  every cusp, and the near-end compact chain is $`+1`$ times example 36's
  oriented tube in $`H_4(U;\mathbb Z)`$ at $`\eta=0`$ for single-valued $`F`$
  (GATE_6_GLOBAL, "The sign relative to example 36"), and for weights
  with branches as classes on the cover where $`\log z`$ is single-valued
  ("Weights with branches"). So (c) is met at all four cusps at $`\eta=0`$: at the near ends in
  $`H_4(U;\mathbb Z)`$, at the far corners by Proposition T⁗ and the review's direct checks, and for weights
  with branches on the cover. At $`\eta\ne0`$, for weights holomorphic on a strip, it is met by Lemma T3,
  parts 1 to 6, with the second edge piece by Lemma O (run 41; an earlier version of this sentence said the
  far ends and $`\eta\ne0`$ were not done). The normalisation is $`-\pi^2i\cdot4M[F]/\eta^2`$, fixed by
  $`F=1`$.
