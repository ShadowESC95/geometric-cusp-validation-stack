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

With a timelike diagonal it is not supplied. So condition 2 remains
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
the latter from integrating $`\pi^2-\phi^2`$. The implementation uses the
conventions $`\mathcal I=-g^2`$ times the circle mean and
$`g\partial_g\Gamma=-8\mathcal I`$. Thus $`\Gamma^{(L)}=-4M_L/L`$.
[Dixon et al., arXiv:2605.28926, Eqs. (2.30)–(2.31) and (6.2)–(6.5)](https://arxiv.org/abs/2605.28926)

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
  normalisation. The Lorentzian period equals this function on the strip
  $`|\operatorname{Re}q|<\eta`$, so this is its continuation. Numerically,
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
  weights of a basis of the twisted cohomology.
  - For $`z^{p\pm1}`$ this goes beyond Theorem G. Their Lorentzian
    integrals diverge, so they are not in its class of weights.
  - It is still an identity of numbers, weight by weight. It does not
    extend by linearity: $`M[F]`$ is defined for forms $`F(z)w`$ only.
- *What it does not give: a statement about classes.* That needs three
  things, all open:
  - a frame of cycles that stays a basis at $`\eta=0`$ (the frame of local
    solutions degenerates there, its normalised determinant proportional
    to $`\eta`$);
  - the tube as a twisted cycle for $`\eta\ne0`$;
  - a map from the position-space chains to the Baikov space.
- Reviewed internally. The review re-derived the formula, checked it
  against Feynman parameters to $`10^{-12}`$, and corrected the scope as
  stated here.

*Ledger* (spacelike diagonals; GATE_6_GLOBAL section 7):

| Step | Where | Relative faces and their control | Status |
| --- | --- | --- | --- |
| $`\Sigma\to\Sigma_\sigma`$ (shrink) | position space, $`\varepsilon=0`$ | infinity, $`m=0`$ (none at the edges: the identity there); coarea sequences | Lemma H5′, Proposition H at $`\varepsilon=0`$; reviewed internally (H5′ once, the proposition twice), corrections applied |
| $`\Sigma_\sigma\to\Sigma_1`$ (null field) | position space, $`\varepsilon=0`$ | tubes around the edges (all $`t`$) and $`L_{12}`$, $`L_3`$, $`L_4`$ (near $`t=1`$), infinity, $`m=0`$; $`O(\delta\int G)+o(1)`$ along sequences | Lemma H5 (reviewed internally twice), Proposition H at $`\varepsilon=0`$; as above |
| $`\Sigma_1\to K`$ (closing in $`\alpha`$) | one chain $`D_\delta`$ over $`B_\delta`$ for each $`\delta`$ (Lemma S) | relative faces $`(\Sigma_1-K)\vert_{B\setminus B_\delta}`$ of vanishing period, absolutely (Lemmas H4, S′) | Lemma S reviewed (arc bound corrected); Lemma S′ reviewed, with corrections |
| $`K\to`$ corner chains near the edges | tubes around the edge and the next edge | regularised circles; the corner chains carry the factors above | Propositions T′, T″, A′, A″; reviewed, with corrections. Proved for the reduced form; lifted to $`X'`$ by Lemma P, where A′ is an identity of integrals only |
| $`K\to`$ the rest | away from the tubes, one divisor at a time | the circle kept where it cannot be shrunk; the faces give the single pole | Propositions R, R′, Lemma M; reviewed, with corrections. Lifted by Lemma P; Lemma M and part 3 of R are identities of integrals only |
| near end $`=`$ tube over the geometric cycle | weighted chart | exact identification of coordinates | Proposition T‴ |
| far end: two corner tori | weighted charts at the next cusp | coordinates identified to leading order: $`a\propto b`$, $`d\propto bY`$, $`z=-x`$; with the orientation of the Lorentzian chain, degree $`-1`$ and residue sign $`-1`$, as at the near end | Proposition T⁗ and the check after it: $`\lvert\text{degree}\rvert=1`$ and the same sign of period at all four cusps |

*What is missing for condition 2 with spacelike diagonals* (after a third
internal review):

1. *One chain from $`\Sigma_1`$ to $`K`$* (GATE_6_GLOBAL Lemma S).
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
   - Still missing:
     - the passage from this $`K`$ to the keyholes of A″, R and R′ as one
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
     - the absolute integrability of those keyholes. It comes from their
       own dominating functions where the circle is small relative to the
       distance to the other zeros, inside the tubes, and for
       $`\operatorname{Re}p`$ outside the range of Proposition H.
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
       (reviewed internally, with corrections). Still needed: six rows of
       W′ that are argued rather than checked (the J2 faces among them).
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
     (six rows argued).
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

**So condition 2 with spacelike diagonals is not closed.** In place:
- items 1, 2 and 3 as stated (item 1 for iterated integrals only);
- item 5;
- item 6 (Lemmas C and P);
- item 7 at $`\eta=0`$, and at $`\eta\ne0`$ for the tubes of the resolved
  coordinates (Lemma T3); for weights holomorphic only near the segment,
  as a compact identity at each corner (Lemma T4);
- item 4's lift (Lemma P);
- the weights of GATE_6_BOUNDS Lemma 3 with a strip wider than
  $`2\pi+4e`$ plus Proposition H's margin, as identities of periods over
  the same chains, superposed from powers (Proposition F);
- the quarter claim of part 2 of R at real and complex base points
  (Proposition P′'s checks, Lemma Q), which item 1's passage and item
  4's chain-level completion use (Lemma A‴, Lemma O).

Remaining:
- in the tameness of $`\tilde R`$, six rows of Proposition W′ that are
  argued rather than checked: the J2 faces at the corner over $`x_3`$ and
  at $`E_{12}`$, part 1's lips at $`T_\infty`$, the J1 annuli at infinity,
  $`H\times E_{0+}`$ in $`Y`$'s zone and $`H\times E_{0-}`$ at $`T_4`$ (the
  solid chains are Proposition W);
- then a review of the whole assembled argument.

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
  (Proposition H at $`\varepsilon=0`$);
- (b) is the ledger above. Of it remain six argued rows of Proposition
  W′. Item 1 holds only for iterated integrals;
- (c) is Propositions T‴ and T⁗ and the orientation check after them:
  each cusp unit covers the tube once, with the same sign of period at
  every cusp, and the near-end compact chain is $`+1`$ times example 36's
  oriented tube in $`H_4(U;\mathbb Z)`$ at $`\eta=0`$ for single-valued $`F`$
  (GATE_6_GLOBAL, "The sign relative to example 36"), and for weights
  with branches as classes on the cover where $`\log z`$ is single-valued
  ("Weights with branches"). So (c) is met at the near end, at
  $`\eta=0`$; the far-end corner tori and $`\eta\ne0`$ are not done.
