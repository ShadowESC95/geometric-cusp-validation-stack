# Gate 6: an explicit integration contour

[GATE_6_BOUNDS.md](GATE_6_BOUNDS.md) left one step open: a global integration
contour on which the regulated integrand is absolutely integrable. It was
needed twice, for the exchange of the Mellin superposition with the loop
integral and for the statement that only the edges produce poles. This
document constructs such a contour, and replaces the appeal to Stirling's
formula in Lemma 4 by elementary bounds.

**Status.** The construction is explicit and implemented, in all three real
kinematic regions and for every light-like square: the constants are derived
from the geometry. The displacement is continuously differentiable. Its
central inequality is proved (Lemma 5). Its global properties, the strips
and the bound at infinity are reduced in section 9 to inequalities between
named constants, each proved, and a certificate evaluates all of them; they
hold across the family of squares. Absolute integrability is proved in
section 10. The regulated integral on the contour is identified with the
Mellin–Barnes form in sections 11 and 12, with proofs, including a direct
proof of the one Fourier inversion that is needed. Nothing here has been
reviewed by a specialist.

Code: `src/geocusp/feynman_contour.py`, `src/geocusp/schwinger.py`. Tests:
`tests/test_gate6_contour.py`, `tests/test_schwinger.py`.
Example 63: `examples/feynman_contour_survey.py`.

## 1. The form of the displacement

Displace the real domain by a purely imaginary vector field:

```math
x_0\ \longmapsto\ x_0+iV(x_0),\qquad V\ \text{real}.
```

Then, exactly,

```math
x_{0i}^2\ \longmapsto\ x_{0i}^2-V^2+2i\,V\!\cdot(x_0-x_i).
```

The imaginary part is linear in $`V`$. Call $`V`$ *admissible for $`i`$ at
$`x_0`$* if $`V\!\cdot(x_0-x_i)\le0`$. Admissible fields form a convex cone,
so fields that are admissible on overlapping regions can be joined by a
partition of unity. This is what makes a global construction possible.

The Feynman prescription is the limit of small admissible $`V`$ near each
cone: the invariant moves into the lower half plane.

## 2. Frame fields

At the cusp $`x_j`$ write $`x_0=x_j+\alpha p_{j-1}+\beta p_j+y_\perp`$,
$`D=2p_{j-1}\!\cdot p_j`$, $`\rho=|y_\perp|^2`$, $`P=(\beta,\alpha)`$. Take
$`D<0`$ first (a spacelike diagonal at this cusp). Let

```math
T=\{\beta\ge0,\ \alpha\le0,\ \beta-\alpha\le1\}
```

be the triangle with vertices $`(0,0)`$, $`(0,-1)`$, $`(1,0)`$, which are
the images of $`x_j`$, $`x_{j-1}`$, $`x_{j+1}`$. Write
$`T=\{\ell_1\le0,\ell_2\le0,\ell_3\le0\}`$ with $`\ell_1=-\beta`$,
$`\ell_2=\alpha`$, $`\ell_3=\beta-\alpha-1`$, and let

```math
\Psi(P)=\sum_{k=1}^3\phi(\ell_k(P)),\qquad
\phi(t)=\begin{cases}0,&t\le0\\ t^3/3,&0\le t\le1\\ t^2-t+\tfrac13,&t\ge1.\end{cases}
```

$`\phi`$ is convex and twice continuously differentiable with
$`0\le\phi''\le2`$. So $`\Psi`$ is convex and $`C^2`$, it vanishes exactly on
$`T`$, and its Hessian is at most $`2\sum_k|\nabla\ell_k|^2=8`$. Let
$`d(P)=\nabla\Psi(P)`$ and define

```math
V_j=\kappa\,(d_\beta\,p_{j-1}+d_\alpha\,p_j)+\nu\,y_\perp,\qquad\kappa,\nu>0 .
```

**Lemma 5.** For $`i\in\{j-1,j,j+1\}`$ and every real $`x_0`$,

```math
V_j\!\cdot(x_0-x_i)\ \le\ -\frac{\kappa|D|}{2}\,\Psi(P)-\nu\rho\ \le\ 0,
\qquad\text{and}\qquad|d(P)|^2\le16\,\Psi(P).
```

*Proof.* A direct computation with $`p_{j-1}^2=p_j^2=0`$ and
$`y_\perp\!\cdot p_{j-1}=y_\perp\!\cdot p_j=0`$ gives

```math
V_j\!\cdot(x_0-x_i)=\frac{\kappa D}{2}\;d\cdot(P-v_i)-\nu\rho ,
```

where $`v_i`$ is the vertex of $`T`$ belonging to $`x_i`$. By convexity
$`\Psi(v)\ge\Psi(P)+d\cdot(v-P)`$, and $`\Psi(v)=0`$ for $`v\in T`$, so
$`d\cdot(P-v)\ge\Psi(P)`$; and $`D<0`$. For the second claim, a non-negative
function whose Hessian is at most $`L`$ satisfies
$`|\nabla\Psi|^2\le2L\Psi`$: otherwise the Taylor bound
$`\Psi(P-\nabla\Psi/L)\le\Psi(P)-|\nabla\Psi|^2/(2L)`$ would make $`\Psi`$
negative. $`\blacksquare`$

An earlier version used $`d=P-\pi_T(P)`$, the vector from the nearest point
of $`T`$. That field is Lipschitz but not differentiable. The present one is
continuously differentiable, and so is the whole displacement $`V`$: the
cutoffs are $`C^1`$; $`m_j`$ and $`g`$ are locally constant where
$`|x_{0,j+2}^2|`$ and $`r`$ are not smooth, $`\Theta_\pm`$ is locally
constant on the time axis through $`c`$ away from $`c`$, and at $`c`$,
where $`\Theta_\pm`$ is not continuous, the outer field is multiplied by
$`g=0`$ (Appendix A.2). Only the ordinary Stokes theorem for a $`C^1`$ map
is needed below.

So $`V_j`$ is admissible for its three invariants everywhere, and strictly
so unless $`\rho=0`$ and $`P\in T`$, that is unless $`x_0`$ lies in the flat
triangle $`\operatorname{conv}(x_{j-1},x_j,x_{j+1})`$. On that triangle the
three invariants are $`\alpha\beta D`$, $`\beta D(1+\alpha)`$ and
$`\alpha D(\beta-1)`$, which vanish only on the two edges at $`x_j`$. The
triangle is exactly the set on which the Landau conditions fail to give a
displacement direction for all three invariants at once.

Near the edge through $`x_j`$ and $`x_{j+1}`$ the longitudinal part
vanishes to second order and the field reduces to the rotation of the
transverse plane used in GATE_6_BOUNDS, with $`\rho\to(1+i\nu)^2\rho`$.

The frame field does not control the fourth invariant $`x_{0,j+2}^2`$.

**Timelike diagonal.** If $`D>0`$ at the cusp, replace $`\kappa`$ by
$`-\kappa`$ in $`V_j`$. The computation in the proof gives
$`(-\kappa D/2)\,d\cdot(P-v_i)-\nu\rho`$, and the bound of Lemma 5 holds with
$`|D|`$. The transverse plane is spacelike for either sign of $`D`$, since
two independent null vectors span a Lorentzian plane. Nothing else changes:
the far fields need only points in the common past and future, which always
exist. In the regions $`(s,t)=(+,-)`$ and $`(-,+)`$ two of the four cusps
have $`D>0`$.

## 3. Far fields

Let $`c_-`$ lie in the common chronological past of the four cusps and
$`c_+`$ in their common future. For $`V=-\kappa'(x_0-c_-)`$,

```math
V\!\cdot(x_0-x_i)=-\kappa'\big[x_{0i}^2+(x_i-c_-)\!\cdot(x_0-x_i)\big].
```

On the future nappe of the cone of $`x_i`$ the first term vanishes and the
second is the product of a future timelike and a future null vector, which
is positive. So this field is admissible near every future nappe at once,
and $`-\kappa'(x_0-c_+)`$ near every past nappe.

A point can be near a future nappe of one cone and a past nappe of another
only in a bounded region: $`x_i-x_j`$ would have to be nearly a difference
of a past and a future null vector, hence nearly causal, and for adjacent
cusps this forces $`x_0`$ to the edge between them.

## 4. The global field

Fix a ball of radius $`R`$ about the centre of the square and a width
$`\delta_0`$.

- Inside the ball: $`V_{\rm in}=\sum_jm_jV_j`$ with
  $`m_j=\chi(|x_{0,j+2}^2|/\delta_0)`$, where $`\chi`$ vanishes on $`[0,1]`$
  and equals 1 on $`[2,\infty)`$. The frame field at $`x_j`$ is switched off
  near the cone of the opposite cusp, the one invariant it does not control.
- Outside $`2R`$: $`V_{\rm out}=-\kappa'\Theta_+(x_0-c_-)-\kappa'\Theta_-(x_0-c_+)`$,
  with $`\Theta_\pm`$ supported where the time coordinate is at least a
  quarter of the spatial distance, in the future or the past.
- In between the two are blended.

![The size of the displacement on a slice through the square](figures/contour_field.png)

The figure shows the size of $`V`$ on the plane $`x=0`$, $`\rho=10^{-3}`$
for the default contour with spacelike diagonals: of order $`10^{-7}`$
where the frame fields act, growing like $`\kappa'|x_0|`$ in the far
field, and zero outside the ball in the directions where no cone has to
be avoided.

**Why something is always switched on.** Near the cone of $`x_i`$ the usable
frames are $`j=i-1,i,i+1`$, with weights
$`\chi(|x_{0,i+1}^2|/\delta_0)`$, $`\chi(|x_{0,i+2}^2|/\delta_0)`$,
$`\chi(|x_{0,i-1}^2|/\delta_0)`$. All three vanish only if $`x_0`$ is within
$`2\delta_0`$ of all four cones. That does not happen:

```math
\min_{x_0\in\mathbb R^4}\ \max_i|x_{0i}^2|\approx0.199
```

for the square used here (numerical minimisation), and $`2\delta_0=0.05`$.
Section 9 proves a weaker bound, 0.0897, which is still enough.
This is the statement that the four cones have no common real point.

**Constants.** $`R`$ is chosen so that the far fields are admissible outside
the ball. $`\delta_0`$ is then chosen so that $`2\delta_0`$ is below the
minimum above. Finally $`\kappa,\nu\ll\delta_0/R^2`$, so that where a frame
field is switched on but does not control an invariant, that invariant is at
least $`\delta_0`$ in modulus and moves by a small fraction of itself. The
values used are $`R=8`$, $`\tau_0=8`$ (the time offset of $`c_\pm`$),
$`\delta_0=0.025`$, $`\kappa=2\times10^{-8}`$, $`\nu=1.5\times10^{-7}`$,
$`\kappa'=2\times10^{-3}`$. Section 9 states the precise conditions.

## 5. Properties

**Proposition 6.** For the field of section 4:

1. near the cone of $`x_i`$, $`\operatorname{Im}x_{0i}^2\le0`$ on the
   contour, and the invariant itself vanishes only on the edges (the
   imaginary part alone also vanishes on the flat triangles);
2. the argument of each invariant stays within a small angle $`e`$ of
   $`[-\pi,0]`$, so on the contour $`|\arg z|\le2\pi+4e`$ for spacelike
   diagonals and $`|\arg z|\le3\pi-0.3`$ when one diagonal is timelike
   (Lemma Q);
3. the invariants vanish on the contour only on the four edge segments;
4. where $`r\le R`$ and the frame at $`x_j`$ has weight 1, in its frame, on
   the contour:
   $`|x_{0,j}^2|\ge\tfrac\nu2\max(\rho,|\alpha\beta D|)`$ if the real
   $`|x_{0,j}^2|\le\delta_0`$, and likewise
   $`|x_{0,j-1}^2|\ge\tfrac\nu2\max(\rho,|\beta D||1+\alpha|)`$,
   $`|x_{0,j+1}^2|\ge\tfrac\nu2\max(\rho,|\alpha D||1-\beta|)`$; all three
   hold in the neighbourhood of $`x_j`$ where the three real invariants are
   at most $`\delta_0`$ in modulus;
5. the map $`x_0\mapsto x_0+iV`$ is a graph over the real domain, with a
   complex Jacobian determinant that does not vanish.

*Argument.* (1) and (3): by Lemma 5 and section 3 every field that is
switched on near a cone is admissible for it; by section 4 at least one
frame field has weight 1 there, and its bound vanishes only on its triangle,
which meets the cone only on the edges. That covers points near a
cone. Away from the cones, for $`r<2R`$ and $`|x_{0i}^2|>\delta_0`$ the
real part has modulus at least $`\delta_0-v^2>0`$. For $`r\ge2R`$ a zero
of the displaced invariant requires $`\vartheta(n^2+n\!\cdot u)=0`$: if
$`\vartheta=0`$ the point is real and in the spacelike wedge, where no
cone is within $`\delta_0`$ by (C3); otherwise $`n\!\cdot u=-n^2`$, and
$`n^2=V^2`$ gives
$`n^2=\kappa'^2\vartheta^2u^2/(1+\kappa'^2\vartheta^2)\le\kappa'^2(\tau_0+\Delta)^2<\delta_0`$,
so the point is near the cone, where the imaginary part is at least
$`2\kappa'M>0`$ in modulus by (C1), a contradiction. (2): by (D) of section 9 each
argument lies in $`[-\pi-e,e]`$; $`\arg z`$ is the sum of two of them minus
the other two, plus $`\pi(\tau_s-\tau_t)`$ from the diagonals.
(4): (F) of section 9. (5): the map is a graph over the real domain; its
complex Jacobian is $`1+i\,\partial V`$ with $`\partial V`$ real, and
$`(1-J)^N\le|\det(1+i\partial V)|\le(1+J)^N`$ with $`J<1`$ the bound of (E)
and $`N`$ the dimension, because the eigenvalues of $`\partial V`$ have
modulus at most $`J`$.

**Lemma P (phases at real points).** At every real point where no
invariant vanishes, with $`\tau_i=1`$ if $`x_{0i}^2>0`$ and 0 otherwise,

```math
\frac{\arg z}{\pi}=\tau_2+\tau_4-\tau_1-\tau_3+\tau_s-\tau_t\in
\begin{cases}[-2,2],&s<0,\ t<0\\ [-1,2],&s>0\\ [-2,1],&t>0.\end{cases}
```

*Proof.* The formula is the Feynman prescription. For $`s,t<0`$ the range
is immediate. Let $`s>0`$, so $`x_3-x_1`$ is timelike; say it points to the
future. The null vectors $`x_2-x_1`$ and $`x_3-x_2`$ have product
$`s/2>0`$, so they have the same time orientation, and their sum points to
the future, so both do. Suppose $`\tau_2=1`$. If $`x_0-x_2`$ points to the
future then $`x_0-x_1=(x_0-x_2)+(x_2-x_1)`$ is a future timelike vector plus
a future null vector, hence timelike: $`\tau_1=1`$. If it points to the
past then $`x_3-x_0=(x_3-x_2)+(x_2-x_0)`$ is timelike: $`\tau_3=1`$. The
same holds with $`x_4`$ in place of $`x_2`$. So
$`\tau_2+\tau_4-\tau_1-\tau_3\le1`$ and $`\arg z\le2\pi`$; the lower bound
$`-\pi`$ is immediate. The case $`t>0`$ is the mirror image. $`\blacksquare`$

On the contour the arguments are not close to their real values near two
cones at once, and the bound $`2\pi`$ is not proved there. It is observed:
`phase_survey` finds $`\arg z/\pi`$ in $`[-2,2]`$, $`[-1,2]`$ and
$`[-2,1]`$ on the contour in the three regions, on 30 000 stress points
each. A search aimed at the cusps gives the same: in the frame of each
cusp, with the two null coordinates and the transverse distance spread
over ten decades and both signs, 6000 points and 25 local maximisations
on each of six squares with a timelike diagonal find
$`\max|\arg z|/\pi`$ between $`1.9999994`$ and $`2.0000000`$. Along the
deformation family with $`\varepsilon`$ up to $`10^{-3}`$ a review found
$`2.000003\pi`$, which may be due to $`\varepsilon`$. Since each argument
can leave its real value by $`e`$, the statement to aim for is
$`2\pi+4e`$. A proof would need, in the quadrant beyond a cusp where the
invariants of that cusp and of both neighbours are negative, an upper
bound $`|\operatorname{Im}x_{0j}^2|\le c\,|\operatorname{Re}x_{0j}^2|`$ in
every zone, and the conditions of section 9 give only lower bounds on the
imaginary parts. I have not found it. What is needed in GATE_6_BOUNDS is
less: a bound strictly below $`3\pi`$. That is proved where the
certificate verifies (Q1) and (Q3).

**Lemma Q (the corner is excluded).** Let one diagonal be timelike and let
conditions (Q1) and (Q3) below hold. Then $`|\arg z|\le3\pi-c_0`$ on the
contour, with $`c_0=0.3`$.

*Proof.* Take $`s>0`$; the case $`t>0`$ is the mirror image. Write
$`a_i\in[-\pi-e,e]`$ for the arguments on the contour, so
$`\arg z=\pi+a_2+a_4-a_1-a_3\ge-\pi-4e`$. Suppose $`\arg z>3\pi-c_0`$. Then
$`a_2>-\gamma`$ and $`a_1,a_3<-\pi+\gamma`$ with $`\gamma=c_0+3e<\pi/2`$, so
on the contour

```math
\operatorname{Re}x_{02}^2>0,\qquad\operatorname{Re}x_{01}^2<0,\qquad\operatorname{Re}x_{03}^2<0,\qquad
|\operatorname{Im}x_{02}^2|\le\tan\gamma\;\operatorname{Re}x_{02}^2 .
```

The real parts are the real invariants minus the same number $`V^2`$. In
the frame of $`x_2`$, where $`D=s>0`$, the real invariants are $`w`$,
$`w+A`$ and $`w+B`$ with $`A=\beta D`$, $`B=-\alpha D`$ and
$`w=-AB/D-\rho`$. The three inequalities give $`A<V^2-w<0`$ and $`B<0`$, so
$`AB>0`$ and $`w<0`$. Hence

```math
V^2<w<0,\qquad|x_{02}^2|<|V^2|,\qquad|\operatorname{Im}x_{02}^2|\le\tan\gamma\,|V^2| .
```

*Claim.* At every real point with $`V^2<0`$ and $`|x_{0i}^2|\le|V^2|`$,

```math
|V^2|\le\mu_Q\,|\operatorname{Im}x_{0i}^2|,\qquad\mu_Q\tan\gamma<1 .
```

Given the claim, $`|V^2|\le\mu_Q\tan\gamma\,|V^2|<|V^2|`$, a contradiction.

*Proof of the claim for $`r\le2R`$.* By (D), $`|V^2|\le v^2<\delta_0/2`$, so
$`|x_{0i}^2|\le\delta_0/2`$ and the frame $`i+2`$ is switched off. Each
remaining frame has $`I_j:=-2V_j\!\cdot n\ge\kappa|D_j|\Psi_j+2\nu\rho_j`$ by
Lemma 5. In Euclidean norm
$`|V_j|^2\le4\kappa^2P^2|d|^2+2\nu^2B^2\rho_j\le64\kappa^2P^2\Psi_j+2\nu^2B^2\rho_j\le\mu I_j`$
with

```math
\mu=\max\Big(\frac{64\kappa P^2}{\min_j|D_j|},\ \nu B^2\Big),
```

where $`|y_\perp|\le B\sqrt\rho`$. At most three frames are on and
$`m_j\le1`$, so $`|V_{\rm in}|^2\le3\mu\,I_{\rm in}`$ with
$`I_{\rm in}=-2V_{\rm in}\!\cdot n=\sum m_jI_j`$. For $`r\le R`$ this is the
claim with $`\mu_Q\ge3\mu`$.

For $`R<r<2R`$, $`V=(1-g)V_{\rm in}+gW`$ with $`W=-\kappa'(x_0-c_\mp)`$,
because $`\Theta=1`$ near a cone by (C2). By (C1),
$`I_W:=-2W\!\cdot n=2\kappa'(n^2+u\!\cdot n)\ge2\kappa'M`$, with $`M`$ the
margin of (C1). Since $`(x_0-c_\mp)^2=n^2+2n\!\cdot u+u^2`$ and
$`2|n\!\cdot u|\le I_W/\kappa'+\delta_0`$,

```math
|W^2|\le\kappa'^2\big(\tfrac32\delta_0+(\tau_0+\Delta)^2\big)+\kappa'I_W\le\mu_WI_W,\qquad
\mu_W=\kappa'\Big(1+\frac{\tfrac32\delta_0+(\tau_0+\Delta)^2}{2M}\Big).
```

For the cross term, $`|W|\le K=\kappa'(2R+\tau_0+\Delta)`$ and
$`2|V_{\rm in}||W|\le\sqrt{3\mu}\,I_{\rm in}+\sqrt{3\mu}\,K^2`$. Adding the
three terms of $`V^2`$,

```math
|V^2|\le\mu_Q\big[(1-g)I_{\rm in}+gI_W\big]=\mu_Q|\operatorname{Im}x_{0i}^2|,\qquad
\mu_Q=\max\Big(3\mu+\sqrt{3\mu},\ \mu_W+\frac{\sqrt{3\mu}\,K^2}{2\kappa'M}\Big).
```

*Proof of the claim for $`r\ge2R`$.* Here $`V=bW`$ with $`0\le b\le1`$, and
$`b>0`$ requires $`\tau>\tfrac14|\xi|`$, so $`n_0\ge2R/\sqrt{17}-\Delta>0`$.
We show that $`V^2<0`$ and $`|n^2|\le|V^2|`$ cannot both hold. Put
$`q=\sqrt{|n^2|}`$, so $`|\vec n|\le n_0+q`$ and
$`n\!\cdot u\ge n_0(u_0-|\vec u|)-q|\vec u|\ge n_0(\tau_0-2\Delta)-q\Delta`$.
If $`n\!\cdot u\ge0`$ then $`|(x_0-c_\mp)^2|=-n^2-2n\!\cdot u-u^2\le|n^2|`$, so
$`|n^2|\le\kappa'^2|n^2|`$, $`n^2=0`$ and $`(x_0-c_\mp)^2>0`$. If
$`n\!\cdot u<0`$ then $`|n\!\cdot u|\le q\Delta`$ and
$`q^2\le\kappa'^2(q^2+2q\Delta)`$, so $`q\le2\kappa'^2\Delta/(1-\kappa'^2)`$,
while $`n_0(\tau_0-2\Delta)\le q\Delta`$. This contradicts (Q3).
$`\blacksquare`$

*Conditions.* (Q1): $`c_0+3e<\pi/2`$ and $`\mu_Q\tan(c_0+3e)<1`$. (Q3):
$`(2R/\sqrt{17}-\Delta)(\tau_0-2\Delta)>2\kappa'^2\Delta^2/(1-\kappa'^2)`$.
The certificate evaluates both. For the default contours
$`\mu_Q`$ is between 0.017 and 0.019 and $`\tan(c_0+3e)\le0.62`$; for
tuned contours $`\mu_Q`$ ranges from 0.005 to 0.020 and
$`\tan(c_0+3e)`$ up to 0.64, and $`\mu_Q\tan(c_0+3e)\le0.013`$
throughout. On samples
the ratio $`|V^2|/|\operatorname{Im}x_{0i}^2|`$ near a cone is at most 0.003
(`corner_ratio`).

Measured on stress samples of 30 000 points in each region (generic points
at three scales, points within $`10^{-4}`$ to $`10^{-1}`$ of one cone, points
near two cones, and points near the four null lines on and off the
segments), next to the bounds proved in section 9:

| Property | $`(-,-)`$ | $`(+,-)`$ | $`(-,+)`$ | Proved bound |
| --- | --- | --- | --- | --- |
| Near-cone pairs tested | 19 520 | 19 369 | 19 441 | |
| Largest $`\operatorname{Im}x_{0i}^2`$ near a cone | $`-2\times10^{-17}`$ | $`-2\times10^{-17}`$ | $`-7\times10^{-17}`$ | $`\le0`$ |
| Largest excursion of $`\arg x_{0i}^2`$ beyond $`[-\pi,0]`$ | 0.0039 | 0.0039 | 0.0039 | 0.108, 0.074, 0.074 |
| Smallest $`\min_i\vert x_{0i}^2\vert /\min(1,\mathrm{dist}_{\rm edges}^2)`$ | $`3\times10^{-7}`$ | $`1\times10^{-7}`$ | $`2\times10^{-7}`$ | $`>0`$ |
| Smallest ratio in item 4, units of $`\nu`$ | 4 258 | 6 920 | 2 364 | $`\ge\tfrac12`$ |
| Largest $`\Vert \partial V\Vert `$ | 0.018 | 0.018 | 0.018 | 0.38, 0.18, 0.18 |

The imaginary parts near a cone are never positive; their size is set by
$`\nu`$ times the squared distance from the flat triangles, which is tiny for
points placed within $`10^{-4}`$ of a cone.

## 6. Consequences

**Absolute integrability.** The regulated integrand is absolutely integrable
on the contour for small $`\eta=-\epsilon>0`$, for weights of polynomial
growth in $`\log z`$ and for $`z^p`$ with $`|\operatorname{Re}p|<\eta`$. For
$`|\operatorname{Re}p|\ge\eta`$ it is not. The proof is section 10.

**The Fubini step of GATE_6_BOUNDS section 5.** On the contour
$`|z^p|\le|z|^{\operatorname{Re}p}e^{\Phi|\operatorname{Im}p|}`$ with
$`\Phi`$ the bound of item 2. For $`|\operatorname{Re}p|<\eta`$ the
integrand is absolutely integrable (Lemma 8′), and
$`|c(p)|\le Ce^{-(W-\delta')|\operatorname{Im}p|}`$ by Lemma 3. If
$`W-\delta'>\Phi`$ the double integral over the contour and over $`p`$
converges absolutely and the order can be exchanged. The lines of the
$`p`$ integral are then moved out to fixed positions; see steps A to D of
GATE_6_BOUNDS section 5.

**The displacement in Proposition 5.** Item 3 is that displacement: off the
edges the contour does not meet any light cone, so the integrand is bounded
on compact sets away from the edges, uniformly in $`\epsilon`$ near 0. This
is the reason to expect the poles to come from neighbourhoods of the edges
only. It is a heuristic remark and nothing uses it: to make it a statement
about analyticity in $`\epsilon`$ one would also need the decay at infinity
(Lemma 9, $`\eta<\tfrac12`$) and, for $`\epsilon\ge0`$, the continuation of
the transverse measure $`w^{2\eta-1}/\Gamma(\eta)`$, which is not
integrable at $`m=0`$ for $`\eta\le0`$. The analyticity in $`\eta`$ that is
proved is Theorem M of GATE_6_BOUNDS, by another route.

**Equality with the Feynman integral.** This is Proposition 8 of section
11 with Lemma 15 of section 12 C, for $`0<\eta<\tfrac12`$;
CUSP_LOCAL_MODEL Theorems 13.3 and 13.4 treat the family
$`x_0+i\lambda V`$ at fixed $`\varepsilon>0`$. An earlier version of this
paragraph gave a one-line argument (no singularity crosses the contour
as $`\lambda`$ varies, the limit $`\lambda\to0`$ is the $`-i0`$
prescription, and infinity contributes nothing by the decay
$`|x_0|^{-8}`$). That is not a proof, for three reasons. $`V`$ vanishes on
the edges, so every contour of the family contains the singular points,
and tubes around them have to be removed. The bounds of section 10
degenerate as $`\lambda\to0`$, so a regulator (the angle $`\varphi`$ of
Proposition 8, or the $`\varepsilon`$ of Theorem 13.3) is needed before
the limit. And on the contour the decay near the light cone of $`c`$ is
$`r^{-4}\max(1,|\varsigma|)^{-4}`$ (Lemma 9), not $`|x_0|^{-8}`$, so the
side at radius $`\rho_0`$ is $`O(\rho_0^{2\eta-1})`$ and vanishes only for
$`\eta<\tfrac12`$.

## 7. Lemma 4 without Stirling

Lemma 4 of GATE_6_BOUNDS used Stirling's bound. The following suffices and
is elementary. From the Weierstrass product,

```math
\frac{|\Gamma(a+iv)|^2}{\Gamma(a)^2}=\prod_{n\ge0}\Big(1+\frac{v^2}{(a+n)^2}\Big)^{-1},
\qquad
\prod_{n\ge1}\Big(1+\frac{v^2}{n^2}\Big)=\frac{\sinh\pi v}{\pi v}.
```

Comparing factor by factor: for $`0<a\le1`$, $`a+n\le n+1`$, so

```math
|\Gamma(a+iv)|^2\le\Gamma(a)^2\,\frac{\pi v}{\sinh\pi v};
\qquad
\text{for }1\le a\le2:\quad
|\Gamma(a+iv)|^2\le\Gamma(a)^2\,(1+v^2)\,\frac{\pi v}{\sinh\pi v}.
```

Also $`\Gamma(1+p)\Gamma(1-p)=\pi p/\sin\pi p`$ exactly, and
$`|\Gamma(\tfrac\eta2+iy)|^2=|\Gamma(1+\tfrac\eta2+iy)|^2/(\eta^2/4+y^2)`$.

In the integrand of $`N_\eta(p)`$ the two $`p`$-dependent Gamma functions
have real parts in a compact subset of $`(0,2]`$, so their product is at
most $`C(1+v^2)^2\,\pi|v|/\sinh\pi|v|\le C'(1+|v|)^5e^{-\pi|v|}`$ with
$`v=\tau-y`$. The weight is at most
$`C(1+y^2)^2(\pi y/\sinh\pi y)^2/(\eta^2/4+y^2)^2`$, whose integral against
$`e^{\pi|y|}(1+|y|)^5`$ is at most $`C/\eta^3`$. Finally
$`\eta^2/\Gamma(2\eta)=2\eta^3/\Gamma(1+2\eta)\le2.3\,\eta^3`$. Therefore

```math
|N_\eta(\sigma+i\tau)|\le C\,(1+|\tau|)^3\,e^{\pi|\tau|},
```

uniformly in $`\eta`$. The power of $`|\tau|`$ is worse than in Lemma 4 and
does not matter: $`c(p)`$ decays like $`e^{-(W-\delta')|\tau|}`$ with
$`W-\delta'>\pi`$ (Lemma 3). The
test `test_elementary_gamma_bounds` checks the three inequalities on a grid.

## 8. Kinematic regions

Real null edges summing to zero have exactly one positive invariant among
$`s,t,u`$, so there are three regions. The construction is the same in all
of them, with the sign change of section 2 at the cusps whose diagonal is
timelike. In those regions two opposite cusps are timelike separated, and
the future cone of one meets the past cone of the other in a sphere; that
sphere lies inside the ball, where the two frame fields of the other two
cusps control both invariants. The table of section 5 and the certificate of
section 9 cover all three regions.

## 9. Proof of Proposition 6 with explicit constants

Norms $`|\cdot|`$ are Euclidean in $`\mathbb R^4`$, and
$`|a\!\cdot b|\le|a||b|`$ for the Minkowski product. Let $`c`$ be the centre
of the square, $`r=|x_0-c|`$, and

```math
\Delta=\max_i|x_i-c|,\qquad P=\max_j|p_j|,\qquad
A_1=\frac{2P}{\min_j|D_j|},\qquad A_2=1+2A_1P,\qquad
\lambda_0=16\kappa A_1P+\nu A_2 .
```

In the frame of $`x_j`$: $`|\alpha|,|\beta|\le A_1|x_0-x_j|`$,
$`|y_\perp|\le A_2|x_0-x_j|`$, and $`|d(P)|\le8|P|`$ because $`d`$ vanishes
at the vertex $`(0,0)`$ and has Lipschitz constant 8. Hence

```math
|V_j|\le\lambda_0|x_0-x_j|,\qquad\operatorname{Lip}(V_j)\le\lambda_0,
```

the second for the same reason. Write
$`n=x_0-x_i`$, $`u^\mp=x_i-c_\mp`$, and $`(\tau,\xi)`$ for the time and space
parts of $`x_0-c`$. The cutoff $`\chi`$ is the cubic smoothstep, with
$`|\chi'|\le\tfrac32`$. The inner field is used for $`r\le R`$, the outer for
$`r\ge2R`$, and $`V=(1-g)V_{\rm in}+gV_{\rm out}`$ in between with
$`|\nabla g|\le\tfrac3{2R}`$. $`\Theta_\pm`$ equals 1 for
$`\pm\tau\ge\tfrac12|\xi|`$ and 0 for $`\pm\tau\le\tfrac14|\xi|`$.

**(H1) A frame field is fully on near every cone.** If
$`\max_i|x_{0i}^2|\le\epsilon`$ then, in the frame of any cusp,
$`|\beta D|,|\alpha D|\le2\epsilon`$, $`|w|\le\epsilon`$,
$`\rho\le\epsilon+4\epsilon^2/|D|`$, and by the exact formula for the far
invariant

```math
\big|x_{0,j+2}^2-D'\big|\le\frac{4\epsilon|D'|}{|D|}+\epsilon
+2\sqrt{\frac{D'u}{D}\Big(\epsilon+\frac{4\epsilon^2}{|D|}\Big)} .
```

If the right side is less than $`|D'|-\epsilon`$ this contradicts
$`|x_{0,j+2}^2|\le\epsilon`$. Let $`\epsilon_*`$ be the largest $`\epsilon`$
for which it is. *Condition:* $`2\delta_0<\epsilon_*`$. Then for
$`|x_{0i}^2|\le\delta_0`$ one of the three weights
$`\chi(|x_{0,i\pm1}^2|/\delta_0)`$, $`\chi(|x_{0,i+2}^2|/\delta_0)`$ equals 1.
($`\epsilon_*`$ is weaker than the true minimum 0.199 but is proved.)

**(A) Inner field near a cone.** For $`|x_{0i}^2|\le\delta_0`$ the weight of
the frame $`i+2`$ vanishes, and by Lemma 5

```math
V_{\rm in}\!\cdot n=\sum_{j\ne i+2}m_jV_j\!\cdot n
\le-\sum_{j\ne i+2}m_j\Big(\frac{\kappa|D_j|}{2}\Psi_j+\nu\rho_j\Big)\le0 .
```

This is exact and needs no condition. By (H1) some $`m_j=1`$, so equality
forces $`x_0`$ into the flat triangle of that frame, where its three
invariants vanish only on the edges.

**(C0) Centres.** *Condition:* $`\tau_0\ge3\Delta`$. Then $`u^-`$ is future
timelike with $`u^-_0\ge\tau_0-\Delta`$ and $`|\vec u^-|\le\Delta`$.

**(C2) Near a cone outside the ball, $`\Theta=1`$.** If
$`|n^2|\le\delta_0`$ then $`|n_0|\ge|\vec n|-\sqrt{\delta_0}`$, so
$`|\tau|\ge|\xi|-(2\Delta+\sqrt{\delta_0})`$. With
$`\xi_0=2(2\Delta+\sqrt{\delta_0})`$: if $`|\xi|\ge\xi_0`$ then
$`|\tau|\ge\tfrac12|\xi|`$; if $`|\xi|<\xi_0`$ then
$`|\tau|\ge\sqrt{R^2-\xi_0^2}`$. *Condition:*
$`R\ge\tfrac{\sqrt5}{2}\xi_0`$. Then $`|\tau|\ge\tfrac12|\xi|`$ in both
cases.

**(C1) Outer field near a cone.** Take $`\tau\ge\tfrac12|\xi|`$, $`r\ge R`$,
$`|n^2|\le\delta_0`$. Then $`n_0\ge r/\sqrt{17}-\Delta`$ and
$`|\vec n|\le n_0+\sqrt{\delta_0}`$, so

```math
n^2+u^-\!\cdot n\ \ge\ -\delta_0+(\tau_0-2\Delta)\Big(\frac{R}{\sqrt{17}}-\Delta\Big)-\Delta\sqrt{\delta_0}.
```

*Condition:* the right side is positive. Then
$`V_{\rm out}\!\cdot n=-\kappa'(n^2+u^-\!\cdot n)<0`$; the past case is the
mirror image. With (A), $`\operatorname{Im}x_{0i}^2\le0`$ near every cone in
all three zones, strictly so where $`g>0`$.

**(C3) The spacelike wedge.** For $`|\tau|\le\tfrac14|\xi|`$ and $`r\ge R`$,
$`|\xi|\ge4R/\sqrt{17}`$ and
$`n^2\le(\tfrac14|\xi|+\Delta)^2-(|\xi|-\Delta)^2`$. *Condition:* this is
below $`-\delta_0`$ at $`|\xi|=4R/\sqrt{17}`$. So no cone comes within
$`\delta_0`$ where the outer field is switched off.

**(D) Phases away from the cones.** Frames $`j\ne i+2`$ contribute a
non-positive imaginary part everywhere, which keeps the argument in
$`[-\pi,0]`$. The frame $`i+2`$ acts only where $`|x_{0i}^2|\ge\delta_0`$ and
$`r\le2R`$, and there $`|2V_{i+2}\!\cdot n|\le2\lambda_0(2R+\Delta)^2`$, while
the real part moves by at most $`|V|^2\le v^2`$ with
$`v=4\lambda_0(2R+\Delta)+\kappa'(2R+\tau_0+\Delta)`$. *Condition:*
$`v^2<\delta_0/2`$. The excursion from this term is at most
$`\arctan[2\lambda_0(2R+\Delta)^2/(\delta_0-v^2)]`$.

For the outer field with $`\Theta=1`$,
$`x_{0i}^2\mapsto(1-i\kappa')^2n^2-2i\kappa'(1-i\kappa')\,n\!\cdot u-\kappa'^2u^2`$.
The imaginary part is positive only if $`n^2+n\!\cdot u<0`$. If
$`n\!\cdot u\ge0`$ then $`n^2<0`$, the imaginary part is at most
$`2\kappa'|n^2|`$ and the real part at most $`-(1-\kappa'^2)|n^2|`$: excursion
at most $`\arctan[2\kappa'/(1-\kappa'^2)]`$. If $`n\!\cdot u<0`$ then
$`|\vec n|\ge2n_0`$, $`|n^2|\ge\tfrac34|\vec n|^2`$ and
$`|n\!\cdot u|\le\Delta|\vec n|`$: excursion at most
$`\arctan[2\kappa'(1+2\Delta/(3(R/\sqrt{17}-\Delta)))]`$. Where
$`0<\Theta<1`$, $`|\tau|\le\tfrac12|\xi|`$, so
$`-n^2\ge\tfrac34|\xi|(|\xi|-4\Delta)`$ and $`|n|\le\tfrac{\sqrt5}{2}|\xi|+\Delta`$:
excursion at most
$`\arctan\{2\kappa'[1+(\tfrac{\sqrt5}{2}+\Delta/|\xi|)(\tau_0+\Delta)/(\tfrac34(|\xi|-4\Delta))]\}`$
with $`|\xi|\ge2R/\sqrt5`$. *Condition:* $`2R/\sqrt5>4\Delta`$. In the blend zone the
real part is $`n^2-V^2`$, of modulus at least $`|n^2|/2`$ because
$`v^2<\delta_0/2\le|n^2|/2`$ there, so the far term is at most twice the
pure outer one. The certificate therefore uses
$`\arctan[4\kappa'\max(1,\cdot,\cdot)]`$ for the far term, which covers
both zones; with it $`e\le0.11`$ for the contours evaluated. The total
excursion bound is the sum of the frame term and the largest of the three
far terms.

In the pure outer zone the factor two needs its own justification in the
second and third cases, where the text above bounds only the imaginary
part: one needs $`|\operatorname{Re}x_{0i}^2|\ge|n^2|/2`$ on the contour.
In the second case the real part is
$`-|n^2|(1-\kappa'^2\vartheta^2)+\kappa'^2\vartheta^2(2|n\!\cdot u|-u^2)`$
with $`\vartheta=\Theta`$, so its modulus is at least
$`|n^2|(1-\kappa'^2(2C_b-1))`$, $`C_b`$ being the constant of that case.
In the third, $`|V^2|\le\kappa'^2(|n|+\tau_0+\Delta)^2`$ against
$`|n^2|\ge\tfrac34|\xi|(|\xi|-4\Delta)`$, and the ratio decreases in
$`|\xi|`$, so it is largest at $`|\xi|=2R/\sqrt5`$. *Conditions:*
$`\kappa'^2\le\tfrac12`$ (so that $`2\kappa'/(1-\kappa'^2)\le4\kappa'`$
in the first case), $`\kappa'^2(2C_b-1)\le\tfrac12`$, and
$`\kappa'^2\big(\tfrac{\sqrt5}2\xi_c+2\Delta+\tau_0\big)^2\le\tfrac38\xi_c(\xi_c-4\Delta)`$
with $`\xi_c=2R/\sqrt5`$ (the ratio decreases in $`|\xi|`$ because
$`\tfrac{d}{d\xi}\log`$ of it is
$`\tfrac{2a}{a\xi+b}-\tfrac1\xi-\tfrac1{\xi-4\Delta}<\tfrac2\xi-\tfrac2\xi=0`$ with
$`a=\tfrac{\sqrt5}2`$, $`b=2\Delta+\tau_0`$). They hold by many orders of magnitude
($`|V^2|/|n^2|\le7\times10^{-6}`$ where the far field moves an argument
out) and are now part of the certificate (`D_far_real_part`). This
paragraph was added after a review that re-derived (D) zone by zone, the
other seven statements that GATE_6_PHASE takes from this document
(Lemma 5, Lemma 6, (H1), (C1), (C2), Proposition 6(3) and
$`|V_{\rm in}|^2\le3\mu I_{\rm in}`$), and tested each with its own
90-digit field on seven squares; it found all eight to hold, six as
written.

**(E) Local diffeomorphism.**
$`|\nabla m_j|\le\tfrac{3}{2\delta_0}\cdot2|x_0-x_{j+2}|\le3(2R+\Delta)/\delta_0`$,
so

```math
\|\partial V_{\rm in}\|\le4\Big[\frac{3(2R+\Delta)^2\lambda_0}{\delta_0}+\lambda_0\Big].
```

For the outer field $`|\nabla\Theta_\pm|\le6|\nabla(\tau/|\xi|)|\le7.5/r`$
where $`\nabla\Theta_\pm\ne0`$ (that is for
$`\tfrac14<|\tau|/|\xi|<\tfrac12`$, where $`|\xi|^2>\tfrac45r^2`$), so
$`\|\partial V_{\rm out}\|\le\kappa'[1+7.5(1+(\tau_0+\Delta)/R)]`$. The blend
adds $`\tfrac3{2R}[4\lambda_0(2R+\Delta)+\kappa'(2R+\tau_0+\Delta)]`$.
*Condition:* the sum is below 1.

**(F) Lower bounds near a cusp.** Let $`r\le R`$, let the frame $`j`$ have
weight 1, and let $`x_{0i}^2=q_i-\rho`$ be one of its three invariants
($`q_j=\alpha\beta D`$, $`q_{j-1}=\beta D(1+\alpha)`$,
$`q_{j+1}=\alpha D(\beta-1)`$) with $`|x_{0i}^2|\le\delta_0`$. By Lemma 6
the modulus on the contour is at least
$`\tfrac12\max(|q_i-\rho|,2\nu\rho)`$. If $`\rho\ge\tfrac12|q_i|`$ then
$`2\nu\rho\ge\nu\max(\rho,|q_i|)`$; otherwise
$`|q_i-\rho|>\tfrac12|q_i|\ge\nu\max(\rho,|q_i|)`$, because
$`\nu\le\tfrac18`$ by (G) ($`B\ge1`$). This is item 4 with $`c=\tfrac12`$.
Where $`|x_{0,j-1}^2|,|x_{0,j}^2|,|x_{0,j+1}^2|\le\delta_0`$ and $`r\le R`$
only the frame $`j`$ is on, with weight 1 by (H1). *Conditions:* (G), (H1).
(An earlier version said "near a cusp" without defining it and "up to the
negligible $`|V|^2`$"; the control of $`V^2`$ is Lemma 6.)

**(G) Lemma 6.** *Condition:* $`\theta\le1`$, with $`\theta`$ as in section
10. (In the code this condition has the key `F_theta_small`.)

**(S) The strips of Lemma 7.** With $`b_0=4\delta_0/\min|D|`$,
$`a_1=\delta_0/(8\max|D|)`$ and
$`\rho_1=\delta_0^2/(256\max(1,\max|D|\,|u|/\min|D|))`$: on a strip
$`|x_{0,j}^2|`$ and $`|x_{0,j+1}^2|`$ are at most
$`a_1\max|D|(1+a_1)+\rho_1`$, and

```math
|x_{0,j+2}^2|\ \ge\ \min|D|\,(b_0-a_1)-a_1\max|D|-\rho_1-2\sqrt{\rho_1\max|D|\,|u|/\min|D|}.
```

*Conditions:* the first is at most $`\delta_0`$; the second is at least
$`2\delta_0`$; $`b_0<\tfrac12`$; and
$`\Delta+2a_1P+B\sqrt{\rho_1}\le R`$, so that the strips lie in the inner
zone (on $`S_j^+`$ with $`\beta<0`$ both $`\beta p_j`$ and $`\alpha p_{j-1}`$
lead away from the edge segment, hence $`2a_1P`$). For the squares of this
section in the normalisation of the certificate (every edge has time
component $`\pm1`$, so $`|p_j|^2=2`$ and
$`B_j^2=4|p_{j-1}||p_j|/|D_j|-1=8/|D_j|-1`$) the last condition follows
from the third and (C2): $`a_1<\tfrac1{64}`$, $`P\le2\Delta`$,
$`\sqrt{\rho_1}\le\delta_0/16`$ and $`B^2<8/\min|D|`$ give
$`\Delta+2a_1P+B\sqrt{\rho_1}<2\Delta+\sqrt{\delta_0}\le R/\sqrt5`$. For a
rescaled square this derivation does not apply and the certificate
evaluates the inequality. (An
earlier version, and the certificate with it, had $`a_1P`$ once. That
expression is exceeded on the strips, by up to a factor 1.4 at sampled
points; the conclusion $`r\le R`$ was never in danger, the left side being
about 1.1 against $`R\ge8`$. The certificates now test the corrected
inequality.)

**(I) Lemma 9.** $`\omega=c_u/2`$ is the fixed point of
$`c_u=(\tau_0-2\Delta)(1/\sqrt{17}-\Delta/(2R))-\Delta\sqrt{\omega/(2R)}`$.
*Conditions:* $`c_u>0`$;
$`\kappa'^2[2(2R+\Delta)(\tau_0+\Delta)+(\tau_0+\Delta)^2]\le\omega R/2`$
and $`2\kappa'^2(\tau_0+\Delta)\le\omega/4`$, which give
$`\kappa'^2(2|n||u|+|u|^2)\le\omega r/4`$ for all $`r\ge2R`$;
and $`2(2\Delta+\sqrt{2\omega R})\le4R/\sqrt5`$ with $`2R>5\omega/4`$, which
give $`|\tau|\ge\tfrac12|\xi|`$ whenever $`|n^2|<\omega r`$, $`r\ge2R`$.
The proof of Lemma 9 also uses $`\kappa'\le\tfrac14`$. It follows from (I)
itself: $`c_u<(\tau_0-2\Delta)/\sqrt{17}`$ and
$`2\kappa'^2(\tau_0+\Delta)\le\omega/4\le c_u/8`$ give
$`\kappa'^2<1/(16\sqrt{17})`$, $`\kappa'<0.13`$. (Also from the
certificate's test $`e<0.2`$, since $`e\ge\arctan4\kappa'`$.)

**The conditions, evaluated.**

| Condition | $`(-,-)`$ | $`(+,-)`$, $`(-,+)`$ |
| --- | --- | --- |
| (H1) $`\epsilon_*`$ against $`2\delta_0=0.05`$ | 0.0897 | 0.345 |
| (C0) $`\tau_0\ge3\Delta`$, with $`\Delta`$ | 0.988 | 1.034 |
| (C1) margin (must be positive) | 5.55 | 5.19 |
| (C2), (C3), wedge margin | hold | hold |
| (D) excursion bound, rad | 0.108 | 0.074 |
| (E) bound on $`\Vert \partial V\Vert `$ | 0.378 | 0.183 |
| (G) $`\theta`$ | $`1.9\times10^{-5}`$ | $`7\times10^{-6}`$ |
| (S) $`b_0`$; margin of the far invariant over $`2\delta_0`$ | 0.092; 0.043 | 0.034; 0.041 |
| (I) $`c_u`$ | 0.921 | 0.884 |

`certificate` computes these from the geometry and the constants, and
`test_every_explicit_condition_of_the_proof_holds` asserts all of them in
each region. A further test checks that the measured excursion and Jacobian
norm are below the proved bounds.

With an earlier choice of constants ($`\kappa=\nu=3\times10^{-6}`$,
$`\delta_0=0.05`$) the sampled properties also held, but conditions (H1),
(D) and (E) did not: the bounds here are not sharp, and the constants were
reduced until every condition holds.

**Every square.** Up to Poincaré transformations and an overall scale, a
light-like square is determined by its kinematic region and one angle, that
is by the cross-ratio $`s/t`$. `tuned_contour` chooses the constants from
the geometry in a fixed order: $`\tau_0=8\Delta`$; $`\delta_0=\epsilon_*/2.5`$;
the smallest $`R`$ meeting (C1) to (C3); $`\kappa'`$ small enough for (D);
and $`\kappa=\nu`$ such that the bound in (E) equals 0.3. Each step can
always be carried out: $`\epsilon_*>0`$ for a non-degenerate square because
the right side of (H1) tends to zero with $`\epsilon`$; (C1) to (C3) hold for
large $`R`$; (D) and (E) hold for small amplitudes. So the conditions can be
met for every non-degenerate square. Evaluated on 30 angles in each region:

| Region | $`s/t`$ covered | $`\epsilon_*`$ | $`R`$ | $`\kappa=\nu`$ | (E) | (D), rad |
| --- | --- | --- | --- | --- | --- | --- |
| $`(-,-)`$ | 0.0057 to 173 | 0.0030 to 0.10 | 7.0 to 8.9 | $`3\times10^{-11}`$ to $`10^{-7}`$ | 0.300 | 0.057 to 0.069 |
| $`(+,-)`$ | $`-174`$ to $`-1.01`$ | 0.0031 to 0.62 | 8.0 to 8.9 | $`3\times10^{-11}`$ to $`10^{-6}`$ | 0.300 | 0.057 to 0.069 |
| $`(-,+)`$ | $`-0.994`$ to $`-0.0057`$ | 0.0031 to 0.62 | 8.0 to 8.9 | $`3\times10^{-11}`$ to $`10^{-6}`$ | 0.300 | 0.057 to 0.069 |

All conditions, including (G), (S) and (I), hold at all 90 squares, and for the same squares rescaled by
0.01 and by 37. The amplitudes shrink as the square degenerates
($`s/t\to0,\infty`$), as they must: the four-cone gap closes. The sampled
properties were also checked at four extreme squares.

**Interval arithmetic.** The table above is floating point at sample
squares. `certificate_iv.interval_certificate` evaluates the same
conditions with intervals, for all squares whose angle lies in a given
interval, with the contour constants fixed at those of its midpoint. Every
comparison is between the upper end of one interval and the lower end of
the other, so a pass is a statement about every square in the range, with
rounding included. Two bounds are replaced by weaker ones that imply them:
$`\arctan x\le x`$, and $`B^2`$ by the trace of the Gram matrix of the
transverse basis. In (I) any $`\omega`$ with $`2\omega\le c_u(\omega)`$
serves in Lemma 9, and $`\omega`$ is taken 2% below the fixed point.

| Region | Angle range | Boxes | $`s/t`$ covered | Result |
| --- | --- | --- | --- | --- |
| $`(-,-)`$ | 0.055 to 3.087 | 12 128 | 0.00076 to 1341 | all conditions hold on every box |
| $`(+,-)`$ | 0.02 to 3.087 | 12 268 | $`-1342`$ to $`-1.0001`$ | all hold |
| $`(-,+)`$ | 0.02 to 3.087 | 12 268 | $`-0.9999`$ to $`-0.00074`$ | all hold |

The cover has since been extended towards the degenerate squares with
boxes whose width is proportional to the distance from the end of the
range (`phase_bound_iv.graded_cover`, which calls the same interval
certificate), and through $`|s/t|=1`$:

| Region | Angle range added | Boxes | $`s/t`$ added | Result |
| --- | --- | --- | --- | --- |
| $`(-,-)`$ | $`10^{-7}`$ to 0.055 | 3 298 | $`2.5\times10^{-15}`$ to 0.00076 | all hold |
| $`(-,-)`$ | 3.087 to $`\pi-10^{-7}`$ | 3 296 | 1341 to $`4.0\times10^{14}`$ | all hold |
| $`(+,-)`$ | 0 to 0.02 | 80 | $`-1.0001`$ to $`-1`$ | all hold |
| $`(+,-)`$ | 3.087 to $`\pi-10^{-7}`$ | 3 296 | $`-4.0\times10^{14}`$ to $`-1342`$ | all hold |
| $`(-,+)`$ | 0 to 0.02 | 80 | $`-1`$ to $`-0.9999`$ | all hold |
| $`(-,+)`$ | 3.087 to $`\pi-10^{-7}`$ | 3 296 | $`-0.00074`$ to $`-2.5\times10^{-15}`$ | all hold |

So the certificate is verified for $`2.5\times10^{-15}\le s/t\le4\times10^{14}`$
in the region $`(-,-)`$ and for $`1\le|s/t|\le4\times10^{14}`$, and the
mirror range, with a timelike diagonal. At $`|s/t|=1`$ the square is a
parallelogram in a plane; a review went through every use of
$`u=-s-t`$ and of the span of the cusps and found the construction
regular there. Towards the degenerate squares the graded cover stops
near a distance of $`10^{-8}`$, in (H1), because (H1) is checked there
unscaled against a float64 gap.

**A second interval engine (run 42).** Every box of the three covers in the first table, and of the graded covers
in the second, was evaluated again with an engine computed by Arb (`arb_interval`, through python-flint) in place
of `mpmath.iv`. Its intervals have exact endpoints, each the lower or upper end of an Arb ball operation at 128
bits, and its sin and cos are exact images.
- Every condition holds on every box: 12 128 and 2 x 12 268 boxes, and the graded covers (3 298 and 3 296 boxes
  in $`(-,-)`$, 3 296 in each of the other regions).
- Every boolean agrees with mpmath's.
- The reported floats agree with mpmath's to $`10^{-12}`$, and on the graded covers, where they reach
  $`4\times10^{14}`$, to one unit in the last place of a double.

Two agreement rules registered before the runs failed as registered, and are kept:
- With Arb's own sin and cos of a wide ball, the enclosures were valid but wider, by up to $`8\times10^{-7}`$
  relative.
- On the graded covers, an absolute tolerance of $`10^{-12}`$ is finer than double resolution.

The two engines share the cover code: formulas, conditions, box edges and control flow. So this checks the interval
arithmetic (rounding, the elementary functions, the decimal constants), not the formulas; it is not a second proof.
- Near the degenerate ends the Arb result rests on the module's exact-image sin and cos. With Arb's own sin and
  cos, the graded boxes fail (H1) from about $`1.5\times10^{-3}`$ from the end.
- An internal review re-ran every box and limit with the landed module (74 954 in all). There was no failure in
  either engine and no boolean differed. Every float agreed to within one unit in the last place of a double, and
  the interval intermediates to $`3\times10^{-27}`$ relative. The review also found and corrected two defects that
  no cover reaches (a sign lost in converting mpmath numbers, and sin and cos at arguments above $`10^{16}`$).

`tests/test_arb_interval.py` repeats this on a subset of boxes.

The rest is settled in GATE_6_PHASE section 7.1 (`geocusp.scaled_limit`).
With $`d`$ the distance of the angle from a degenerate end and the
constants prescribed as functions of $`d`$,
$`\delta_0=\tfrac3{64}|D'|`$, $`\kappa=\nu=2^{-20}\delta_0|D'|`$,
$`\kappa'=2^{-9}|D'|^{1/2}`$, $`R=\tau_0=9`$, every condition of this
section, written in scaled variables in which the powers of $`d`$ are
divided out, is verified in interval arithmetic for all $`0<d\le0.1`$, at
both ends of $`(-,-)`$ and at the degenerate end of each timelike region.
Together with the uniform covers, every light-like square has a contour
that satisfies all the conditions: every $`s/t>0`$ in $`(-,-)`$, and every
square with a timelike diagonal, $`|s/t|=1`$ included. An independent
review found this proved as written. What does not survive the limit is
the size of the constants: $`\delta_0\propto d^2`$, $`\kappa=\nu\propto d^4`$
and $`\kappa'\propto d`$, so the quantitative bounds that scale with them
(Lemma 6, the strips of Lemma 7, Lemma 9) degenerate, and nothing here
bounds the integral uniformly as the square degenerates. Near the end of
the range the float64 implementation of the field is not an accurate
realisation of the contour; the statements concern the mathematical
contour. The numbers in the next paragraph refer to the original ranges.

On these ranges $`e\le0.093`$ and $`\mu_Q\le0.0201`$, with
$`\tan(c_0+3e)\le0.66`$, so $`\mu_Q\tan(c_0+3e)\le0.014`$. For (H1) the value
of $`\epsilon`$ is taken 1% below the floating-point gap and the
contradiction is then verified in intervals at that value, which is all
(H1) needs. The exact transverse norm is
$`B^2=\max(1,|v|^2/(a\!\cdot b)^2)`$ in the notation below; the bound used
is larger by at most 1. An independent review re-ran the three full
covers, with every box passing, checked that boxes outside the ranges
fail, and compared the interval version with the floating-point
certificate line by line: no condition is missing and every comparison is
in the safe direction. An earlier version
covered only $`0.023\le s/t\le33.6`$ and the corresponding timelike ranges;
it failed further out because of the way a transverse basis was chosen,
not because of the conditions. The bound for $`B`$ is now in closed form:
the edges of this family have no component along one spatial axis, so that
axis is transverse with Euclidean norm 1, and the other transverse
direction is
$`v=(a_1b_3-a_3b_1,\ a_0b_3-a_3b_0,\ 0,\ a_1b_0-a_0b_1)`$ for edges $`a,b`$,
with $`-v^2=(a\!\cdot b)^2`$; hence $`B^2\le1+|v|^2/(a\!\cdot b)^2`$. Closer
to the degenerate squares the four-cone gap of (H1) closes and finer boxes
are needed; no finite cover with fixed constants reaches the degenerate
squares, which is why GATE_6_PHASE section 7.1 scales the constants with
the square. What interval arithmetic certifies is the list of
inequalities; that those inequalities imply the properties of the contour
is the content of the proofs above.

**Dimension.** By Proposition 7 of section 11 the same constants serve in
every dimension. As a check of that conclusion, 4000 points near the
$`D`$-dimensional cones were sampled in $`4+1`$, $`4+2`$ and $`4+3`$
dimensions in each region: the largest imaginary part near a cone is
negative in every case (between $`-2\times10^{-11}`$ and
$`-2\times10^{-10}`$) and the largest excursion of an argument is 0.0003.

## 10. Absolute integrability, line by line

Throughout, $`0<\eta<\tfrac12`$ ($`\eta=-\epsilon`$), the weight satisfies
$`|f(L)|\le A(1+|L|)^q`$, and in $`D=4+2\eta`$ dimensions the transverse space
has dimension $`2+2\eta`$, so the transverse measure is
$`\rho^{\eta}d\rho`$ times a finite angular measure. The three invariants of
a frame depend on the transverse coordinates only through $`\rho`$; the
frame field is $`\nu y_\perp`$ in every transverse direction and Lemma 5 is
unchanged.

The integral bounded in this section is the one of section 12 C: over
$`(x_0,m)`$, $`m\ge0`$, of
$`(2\pi^\eta/\Gamma(\eta))\,h\,w^{2\eta-1}\det(1+i\partial V)`$ with
$`w=m(1+i\sigma)`$ and the $`5\times5`$ Jacobian of the field of $`k=1`$. Its
modulus is at most $`(2\pi^\eta/\Gamma(\eta))(1+J)^5|h|\,m^{2\eta-1}`$, by
(E) and $`|1+i\sigma|\ge1`$. With $`\rho`$ the full transverse variable
(including $`m^2`$), $`d^4x_0\,m^{2\eta-1}dm`$ is
$`\tfrac{\pi|D|}{4\eta}d\alpha\,d\beta\,\rho^\eta d\rho`$ on functions of
$`(\alpha,\beta,\rho)`$, and $`2\pi B(\eta,\tfrac32)\,d\tau\,s^{2+2\eta}ds`$ on
functions of $`\tau`$ and the length $`s`$ of the space part. The pointwise
bounds below (Lemmas 6, 7 and 9) hold in $`\mathbb R^{1,3+k}`$ for every
$`k`$; the integrals are for $`0<\eta<\tfrac12`$ only (Appendix A.9).

**Lemma 6.** Let $`r\le R`$ and $`|x_{0i}^2|\le\delta_0`$. Then

```math
|V^2|\le\frac\theta2\,\big|\operatorname{Im}x_{0i}^{2\,\rm def}\big|,
\qquad
\big|x_{0i}^{2\,\rm def}\big|\ \ge\ \tfrac12\max\Big(|x_{0i}^2|,\ \big|\operatorname{Im}x_{0i}^{2\,\rm def}\big|\Big),
\qquad
\theta=\max\Big(\frac{512\kappa P^2}{\min_j|D_j|},\ 8\nu B^2\Big),
```

where $`B`$ is the largest Euclidean norm of a transverse vector with
$`y_\perp^2=-1`$, over the four frames, and "def" denotes the value on the
contour. Moreover
$`|\operatorname{Im}x_{0i}^{2\,\rm def}|\ge2\nu\rho_{j}`$ for any frame $`j`$
with $`m_j=1`$ that controls $`i`$.

*Proof.* Near the cone of $`x_i`$ the frame $`i+2`$ is off, so every active
frame controls $`i`$ and, with
$`b_j=\tfrac{\kappa|D_j|}{2}\Psi_j+\nu\rho_j`$, Lemma 5 gives
$`|\operatorname{Im}x_{0i}^{2\,\rm def}|=2|V\!\cdot n|\ge2\sum_jm_jb_j`$. On
the other hand $`|d_\beta p_{j-1}+d_\alpha p_j|\le\sqrt2P|d_j|`$ and
$`|y_\perp|\le B\sqrt{\rho_j}`$, so
$`|V_j|^2\le4\kappa^2P^2|d_j|^2+2\nu^2B^2\rho_j\le64\kappa^2P^2\Psi_j+2\nu^2B^2\rho_j`$
by the second part of Lemma 5. At most three frames are active (the
frame $`i+2`$ is off; the factor 4 below is then an upper bound for 3) and
$`m_j\le1`$, so

```math
|V^2|\le|V|^2\le4\sum_jm_j|V_j|^2
\le\sum_jm_j\Big[\frac{512\kappa P^2}{|D_j|}\cdot\frac{\kappa|D_j|}{2}\Psi_j+8\nu B^2\cdot\nu\rho_j\Big]
\le\theta\sum_jm_jb_j .
```

This is the first claim. The real part on the contour is
$`x_{0i}^2-V^2`$. If $`|\operatorname{Im}|\ge|x_{0i}^2|`$ the modulus is at
least $`|\operatorname{Im}|`$; otherwise it is at least
$`|x_{0i}^2|-\tfrac\theta2|\operatorname{Im}|\ge(1-\tfrac\theta2)|x_{0i}^2|`$.
With $`\theta\le1`$ both are at least half the maximum.
$`\blacksquare`$

For the contours used $`\theta`$ is between $`10^{-6}`$ and $`3\times10^{-4}`$.
On samples the ratio $`|V^2|/|\operatorname{Im}|`$ never exceeds
$`\theta/2`$ and the second ratio is 1.000.

**Strips.** In the frame of $`x_j`$ let

```math
S_j^+=\{-a_1\le\beta\le1-b_0,\ |\alpha|\le a_1,\ \rho\le\rho_1\},
```

and let $`S_j^-`$ be the same with the roles of $`\alpha`$ and $`-\beta`$
exchanged (the strip around the other edge at $`x_j`$). Choose
$`b_0=4\delta_0/\min_j|D_j|`$, and $`a_1,\rho_1`$ small enough that on the
strip $`|x_{0,j}^2|\le\delta_0`$, $`|x_{0,j+1}^2|\le\delta_0`$ and
$`|x_{0,j+2}^2|\ge2\delta_0`$ (conditions (S) of section 9); explicitly
$`a_1=\delta_0/(8\max|D|)`$ and
$`\rho_1=\delta_0^2/(256\max(1,\max|D|\,|u|/\min|D|))`$. With
$`b_0<\tfrac12`$ (a condition of (S)), $`S_j^+`$ and $`S_{j+1}^-`$ together cover a
neighbourhood of the edge from $`x_j`$ to $`x_{j+1}`$, and the eight strips
cover a neighbourhood of all four edges.

**Lemma 7.** On $`S_j^+`$: the frame $`j`$ is fully on, and the four
bounds below hold. On $`S_j^-`$ the same holds with $`j+1`$ and $`j-1`$, and
$`\alpha`$ and $`\beta`$, exchanged.

```math
|x_{0,j}^{2\,\rm def}|\ge\nu\rho,\qquad
|x_{0,j+1}^{2\,\rm def}|\ge\frac\nu4\max\Big(\rho,\frac{|\alpha D|b_0}{2}\Big),\qquad
|x_{0,j-1}^{2\,\rm def}|\ge\frac\nu4\max\Big(\rho,\frac{|\beta D|}{2}\Big),\qquad
|x_{0,j+2}^{2\,\rm def}|\ge\delta_0 .
```

*Proof.* $`m_j=\chi(|x_{0,j+2}^2|/\delta_0)=1`$. The frames $`j-1`$ and
$`j+2`$ are off because $`x_{0,j+1}^2`$ and $`x_{0,j}^2`$ are within
$`\delta_0`$ of zero; the frame $`j+1`$ may be partly on and controls
$`x_{0,j}^2`$ and $`x_{0,j+1}^2`$. So Lemma 6 applies to $`i=j`$ and
$`i=j+1`$ with $`|\operatorname{Im}|\ge2\nu\rho`$. This gives the first
bound. For the second, $`x_{0,j+1}^2=\alpha D(\beta-1)-\rho`$: if
$`\rho\le\tfrac12|\alpha D|(1-\beta)`$ its modulus is at least
$`\tfrac12|\alpha D|b_0`$, otherwise $`2\nu\rho\ge\nu|\alpha D|b_0`$; with
Lemma 6 the modulus on the contour is at least half of
$`\max(|x_{0,j+1}^2|,2\nu\rho)`$. For the third, if
$`|x_{0,j-1}^2|\le\delta_0`$ the same argument applies with
$`x_{0,j-1}^2=\beta D(1+\alpha)-\rho`$; if not, the modulus on the contour is
at least $`\delta_0-v^2\ge\delta_0/2`$, which exceeds the right side: that
is at most $`\tfrac\nu4\max(\rho_1,\tfrac12\max|D|)`$ because
$`|\beta|\le1`$; $`\rho_1\le\delta_0`$ by (S) and $`\nu\le\tfrac18`$ by (G);
and $`\nu\max|D|\le2\nu P^2\le2\lambda_0(2R+\Delta)^2<\delta_0/6`$ by (E).
The fourth follows from $`|x_{0,j+2}^2|\ge2\delta_0`$ and
$`v^2<\delta_0/2`$. $`\blacksquare`$

On samples of the strips the four left sides exceed the right sides by
factors between 3.9 and $`5\times10^7`$.

**Lemma 8 (the strip integral).** For $`\eta'>0`$,

```math
\int_{S_j^+}\frac{\rho^{\eta'}\,d\alpha\,d\beta\,d\rho}
{\rho\,\max(\rho,|\alpha|)\,\max(\rho,|\beta|)}
\le C\int_0^{\rho_1}\rho^{\eta'-1}\big(1+\log\tfrac1\rho\big)^2d\rho<\infty .
```

*Proof.* $`\int_{-1}^{1}d\alpha/\max(\rho,|\alpha|)=2(1+\log(1/\rho))`$ for
$`\rho\le1`$, and the same for $`\beta`$. $`\blacksquare`$

**Consequence on the strips.** By Lemma 7 the integrand is at most
$`C\,\nu^{-3}\delta_0^{-1}\rho^{\eta}(1+|L|)^q/[\rho\max(\rho,|\alpha|)\max(\rho,|\beta|)]`$.
Each invariant on the contour lies between $`\tfrac\nu4\rho`$ and a
constant in modulus, so $`|L|\le C(1+\log(1/\rho))`$ and
$`(1+|L|)^q\le C\rho^{-\eta/2}`$. Lemma 8 with $`\eta'=\eta/2`$ gives
convergence.

**Lemma 8′ (powers $`1\pm p`$).** Let $`\sigma=\operatorname{Re}p`$. With
the powers $`1-\sigma`$ on $`x_{0,j}^2`$ and $`1+\sigma`$ on its two
neighbours, or the reverse,

```math
\int_{S_j^+}\frac{\rho^{\eta}\,d\alpha\,d\beta\,d\rho}
{\rho^{1\mp\sigma}\,\max(\rho,|\alpha|)^{1\pm\sigma}\,\max(\rho,|\beta|)^{1\pm\sigma}}
\le C_\sigma\int_0^{\rho_1}\rho^{\eta-1-|\sigma|}d\rho ,
```

which is finite if and only if $`|\sigma|<\eta`$.

*Proof.* For $`a>1`$,
$`\int_{-1}^1d\alpha/\max(\rho,|\alpha|)^a\le2a\rho^{1-a}/(a-1)`$; for
$`a<1`$ it is at most $`2/(1-a)`$. With the upper signs and $`\sigma>0`$
the two neighbours give $`\rho^{-2\sigma}`$ and the first factor
$`\rho^{-1+\sigma}`$. With $`\sigma<0`$ the neighbours give a constant and
the first factor $`\rho^{-1-|\sigma|}`$. The lower signs exchange the two
cases. $`\blacksquare`$

So for $`z^p`$ the strips converge when $`|\operatorname{Re}p|<\eta`$: by
Lemma 7 each factor $`|x^2|^{-(1\pm\sigma)}`$ is bounded by the
corresponding factor above, and $`|z^{i\tau}|\le e^{\Phi|\tau|}`$. The
bound cannot be improved by the sharper lower bounds of Proposition 6: in
the region $`\rho\sim|\alpha|\ll|\beta|\ll1`$ the three moduli are of the
order of $`\rho`$, $`|\alpha|`$ and $`|\beta|`$, and the integral of
$`|z|^{\sigma}`$ behaves like $`\int d\beta\,\beta^{\eta-1-\sigma}`$. The
divergence is real. Elsewhere in the ball and at infinity the argument
below is unchanged, since the powers still sum to 4 and are positive. The
test `test_strip_integral_with_powers_converges_only_below_the_regulator`
checks the threshold.

**The rest of the ball.** Let $`K`$ be the set $`r\le2R`$ with the open
strips removed. On $`K`$ no invariant vanishes: near a cone and inside $`R`$
by (A), where equality in Lemma 5 forces the point onto an edge; near a cone
in the blend zone by (C1); elsewhere because the modulus is at least
$`\delta_0-v^2`$. $`K`$ is compact and the invariants are continuous, so
they are bounded below on $`K`$ and the integrand is bounded.

**Lemma 9 (infinity).** For $`r\ge2R`$ and $`y=x_0-c`$,

```math
|x_{0i}^{2\,\rm def}|\ \ge\ c_\infty\,\kappa'\max\big(r,|y^2|\big).
```

*Proof.* On this zone $`V=-\kappa'\Theta(n+u)`$, so
$`V^2=\kappa'^2\Theta^2(n^2+2n\!\cdot u+u^2)`$ exactly. Let

```math
c_u=(\tau_0-2\Delta)\Big(\frac{1}{\sqrt{17}}-\frac{\Delta}{2R}\Big)-\Delta\sqrt{\frac{\omega}{2R}},
\qquad\omega=\tfrac12c_u ,
```

which is positive by condition (I) of section 9. If $`|n^2|\ge\omega r`$, the real part on the
contour is at least
$`|n^2|(1-\kappa'^2)-\kappa'^2(2|n||u|+|u|^2)\ge\tfrac12|n^2|`$, because
$`\kappa'^2(2|n||u|+|u|^2)\le\tfrac14\omega r`$ by (I), and
$`\kappa'^2\le\tfrac14`$. If
$`|n^2|<\omega r`$, the argument of (C2) with $`\delta_0`$ replaced by
$`\omega r`$ gives $`\Theta=1`$, and that of (C1) gives
$`n\!\cdot u\ge(\tau_0-2\Delta)(r/\sqrt{17}-\Delta)-\Delta\sqrt{\omega r}\ge c_ur`$,
so $`|\operatorname{Im}|=2\kappa'|n^2+n\!\cdot u|\ge2\kappa'(c_u-\omega)r=\kappa'c_ur`$.
In the first case the modulus is at least
$`\tfrac12|n^2|\ge2\kappa'\max(|n^2|,\omega r)`$ (as $`\kappa'\le\tfrac14`$),
in the second at least $`2\kappa'\omega r>2\kappa'|n^2|`$; so it is at
least $`2\kappa'\min(1,\omega)\max(r,|n^2|)`$. Finally
$`|n^2-y^2|\le3\Delta r`$, so
$`\max(r,|n^2|)\ge\max(r,|y^2|)/(1+3\Delta)`$, and
$`c_\infty=2\min(1,\omega)/(1+3\Delta)`$. (The conditions (I) are
homogeneous in the unit of length; $`c_\infty`$ is not, through
$`\min(1,\omega)`$ and $`1+3\Delta`$. Lengths are in units in which
$`\Delta`$ is of order one.) $`\blacksquare`$

On samples the ratio is at least 5 in units of $`\kappa'`$.

With $`y=(\tau,\xi)`$, $`|y^2|=\big||\tau|-|\xi|\big|(|\tau|+|\xi|)\ge|\varsigma|\,r`$
where $`\varsigma=|\tau|-|\xi|`$ and $`\xi`$ is the space part including
the extra coordinate, of length $`s`$. Hence the integrand is at most
$`C\,r^{-4}\max(1,|\varsigma|)^{-4}`$ times powers of $`\log r`$, the
measure is a constant times $`d\tau\,s^{2+2\eta}ds`$, and, since
$`r\ge s`$,

```math
\int_{r\ge2R}\frac{d\tau\,s^{2+2\eta}ds\,(1+\log r)^q}{r^4\max(1,|\varsigma|)^4}
\le C\int^\infty s^{2\eta-2}(1+\log s)^q\,ds<\infty
```

for $`\eta<\tfrac12`$, the $`\tau`$ integral at fixed $`s`$ being bounded
by $`2\int d\varsigma\,(1+\log(1+|\varsigma|))^q/\max(1,|\varsigma|)^4`$
times $`(1+\log s)^q`$. The restriction $`\eta<\tfrac12`$ is sharp: for
integer $`k\ge1`$ extra dimensions the same bound gives
$`\int^\infty s^{k-2}ds`$, and the integral over $`r\ge2R`$ is in fact not
absolutely convergent, because near the cone all four invariants are of
order $`r`$ and not $`r^2`$ (Appendix A.9).

Strips, the rest of the ball and infinity exhaust the contour, and the
Jacobian and the radial factor are bounded as stated at the start of this
section. So the regulated integrand is absolutely integrable.
$`\blacksquare`$

## 11. The regulated integral on the contour

**Correction: the extra dimensions are displaced too.** In $`D=4+k`$
dimensions the point is $`(x_0,e)`$ with $`e\in\mathbb R^k`$, and every
invariant is $`X_i=x_{0i}^2-e\!\cdot e`$. An earlier version of this section
treated $`\mu=e\!\cdot e`$ as a real shift and used the four-dimensional
contour for every $`\mu`$. That is wrong once $`\mu>\delta_0`$: the frame
field of the opposite cusp is then switched on near the surface
$`x_{0i}^2=\mu`$ and can move it to the wrong side. On 19 865 points of that
surface at $`\mu=5\delta_0`$, 994 are displaced to the wrong side.

The remedy is to carry out the same construction in
$`\mathbb R^{1,3+k}`$. The transverse space of each frame gains the
coordinates $`e`$, so $`\rho\to\rho+e\!\cdot e`$; the frame field gains the
component $`\nu e`$, the far fields the component $`-\kappa'e`$; the cutoffs
use the $`D`$-dimensional invariants. Lemma 5, Lemmas P and Q of section 5
(with $`\rho`$ replaced by $`\rho+\mu`$ and $`\vec n`$ including $`e`$),
sections 4 and 9, and the pointwise bounds of section 10 (Lemmas 6, 7 and
9) hold verbatim, with Euclidean norms taken in $`\mathbb R^{4+k}`$;
Appendix A writes this out. The integrals of section 10 are those of the
reduced picture of section 12 C with $`0<\eta<\tfrac12`$. For integer
$`k\ge1`$ the integral over $`r\ge2R`$ is not absolutely convergent (the
bound of Lemma 9 integrates to $`\int^\infty s^{k-2}ds`$): the contour
serves $`4<D<5`$. (An earlier version said that section 10 holds verbatim;
that is true of its bounds, not of its integrals.) With this
contour no point of any surface $`x_{0i}^2=\mu`$ is displaced to the wrong
side (0 of 19 865 at $`\mu=5\delta_0`$, and 0 at $`\mu=1,4,50`$), and the
survey of section 5 in $`4+1`$ dimensions gives the same results, with
near-cone points at $`\mu`$ up to $`4.5\times10^4`$. Non-integer $`k=2\eta`$
is reached in the usual way: the integrand and the field depend on $`e`$
through $`|e|`$ and a radial factor, so the integral reduces to the
integral of the form of section 12 C,
$`(2\pi^\eta/\Gamma(\eta))\,h\,w^{2\eta-1}dw\wedge d^4z`$ with
$`w=m(1+i\lambda\sigma)`$. On the real domain this is the weight
$`m^{2\eta-1}dm`$; on the contour $`|w^{2\eta-1}|\le m^{2\eta-1}`$ for
$`\eta<\tfrac12`$.

**Proposition 7 (dimension).** Let $`k\ge1`$ and extend the field to
$`\mathbb R^{1,3+k}`$ as above: the frame fields gain $`\nu e`$, the far
fields $`-\kappa'\Theta_\pm e`$, and the cutoffs $`m_j`$, the blend $`g`$ and
$`\Theta_\pm`$ are evaluated with the $`D`$-dimensional invariants
$`x_{0i}^2-\mu`$, $`\mu=e\!\cdot e`$, the $`D`$-dimensional radius and the
space part $`(\xi,e)`$. Then every condition of section 9, (H1), (A),
(C0) to (C3), (D), (E), (F), (G), (S), (I), and (Q1), (Q3), (Q4) of
sections 5 and 11, holds with the same constants as for $`k=0`$.

*Proof.* The derivations of those conditions use only the following, each
of which is unchanged or improved.

- The points $`x_i`$, $`c`$, $`c_\pm`$ have $`e=0`$. So $`\Delta`$, $`P`$,
  $`D_j`$, $`u^\mp`$ and all products of these vectors are those of
  $`k=0`$, and $`n\!\cdot u`$ does not involve $`e`$.
- In the frame of $`x_j`$ the coordinates $`\alpha,\beta`$ do not involve
  $`e`$, and $`\rho`$ is replaced by $`\rho+\mu`$. The three invariants of
  the frame depend on the transverse position only through $`\rho+\mu`$,
  and Lemma 5 holds with $`\rho+\mu`$ by the same computation, since $`e`$
  is orthogonal to $`p_{j-1},p_j`$.
- The far invariant is
  $`D'(1+\alpha-\beta)+w+2\sqrt{\rho D'u/D}\cos\theta`$ with
  $`w=\alpha\beta D-\rho-\mu`$ and the square root involving the
  four-dimensional $`\rho\le\rho+\mu`$. The bound of (H1) and the strip
  bounds (S) use only an upper bound on that square root.
- Euclidean norms, with $`|x_0-x_j|`$ now the norm of $`(x_0-x_j,e)`$ in
  $`\mathbb R^{4+k}`$: $`|(y_\perp,e)|\le A_2|x_0-x_j|`$ because $`A_2\ge1`$, and
  the largest Euclidean norm $`B`$ of a transverse vector of unit Minkowski
  length is unchanged because $`B\ge1`$. Hence $`|V_j|\le\lambda_0|x_0-x_j|`$
  and $`\operatorname{Lip}(V_j)\le\lambda_0`$ still hold: the new block of
  $`\partial V_j`$ is $`\nu`$ times the identity and $`\nu\le\lambda_0`$.
- Gradients of the cutoffs: $`|\nabla x_{0i}^2|=2|x_0-x_i|`$ in every
  dimension, and $`|\nabla(\tau/|\xi|)|`$ is bounded as before with
  $`|\xi|`$ the full space part. So (E) is unchanged.
- The time and space decomposition used in (C0) to (C3), (I) and (Q3),
  (Q4) is that of $`\mathbb R^{1,3+k}`$: every inequality there is between
  $`\tau`$, $`|\xi|`$ (now including $`e`$), $`\Delta`$, $`\tau_0`$ and $`R`$.
- At most three frames are switched on near a cone, as before.

For non-integer $`k=2\eta`$ the integrand and the field depend on $`e`$
only through $`m=|e|`$, and the integral is the one of section 12 C over
$`(x_0,m)`$, $`m\ge0`$: the form
$`(2\pi^\eta/\Gamma(\eta))\,h\,w^{2\eta-1}dw\wedge d^4z`$,
$`w=m(1+i\lambda\sigma)`$, which on the real domain is the weight
$`m^{2\eta-1}dm`$. Its field and invariants are those of $`k=1`$ restricted
to $`e\ge0`$, and $`|w^{2\eta-1}|\le m^{2\eta-1}`$ for $`\eta<\tfrac12`$
because $`|1+i\lambda\sigma|\ge1`$. So the case $`k=1`$ gives every
pointwise property, the bound on the Jacobian and the dominating
functions. $`\blacksquare`$

One thing the case $`k=1`$ does not give: an application of Stokes'
theorem in the variables $`(x_0,m)`$ has a boundary face at $`m=0`$, which
has to be shown to contribute nothing. Lemma 15 does this for the
integrand of Proposition 8; for the family used in CUSP_LOCAL_MODEL
section 13 it is done there.

The proof above is a summary. It was first a proof by inspection of the
derivations in section 9, with which a second automated review agreed
condition by condition. The derivations are now written out for every
$`k\ge0`$: [GATE_6_PHASE.md](GATE_6_PHASE.md) section 9.8 proves Lemma 5,
(H1), (A), (C0) to (C3), (D) and Proposition 6(3), and Appendix A of this
document the rest: the continuous differentiability of $`V`$ and (E),
(F), (G) with Lemma 6, (S) with Lemma 7, (I) with Lemma 9, Lemma Q with
(Q1) and (Q3), and (Q4) with Lemma 10. Writing them out changed three
things, all now in the text: the fourth condition of (S), the precise
form of (F), and the scope of section 10, whose integrals are those of
$`D=4+2\eta`$ with $`0<\eta<\tfrac12`$ and not of integer $`k\ge1`$. The
certificate evaluates the four-dimensional constants; they are the
constants in every dimension. The survey in $`4+1`$ dimensions is a
numerical check of the conclusion.

**Proposition 8 (parametric representation).** Let $`a_i`$ be complex with
$`\sum a_i=4`$, in one of two cases: all $`a_i=1`$, or $`a_1=a_3=1+p`$,
$`a_2=a_4=1-p`$ with $`|\operatorname{Re}p|<\eta`$. (Steps 1 to 4 hold for
any $`0<\operatorname{Re}a_i<2`$. Step 5 needs in addition
$`|\operatorname{Re}(a_i+a_{i+1})-2|<\eta`$ for adjacent pairs, which makes
$`\prod\alpha_i^{\operatorname{Re}a_i-1}A_\alpha(0)^{\eta-2}`$ integrable at
the edges $`\alpha_i=\alpha_{i+1}=0`$ of the simplex, where the integrand
scales like $`\lambda^{\operatorname{Re}(a_i+a_{i+1})+\eta-3}d\lambda`$; in
the two cases $`a_i+a_{i+1}=2`$. Step 6 has a dominating function only in
these two cases.) Let $`0<\eta<\tfrac12`$. Here $`(-X_i)^{-a_i}`$ is the
branch with $`\arg(-X_i)\in[-e,\pi+e]`$, which is where (D) puts it on the
contour; with it $`z^p=(s/t)^p\prod(-X_i)^{-(a_i-1)}`$ has $`\arg z`$ as in
GATE_6_BOUNDS section 1. The regulated integral of
$`\prod(-X_i)^{-a_i}`$ over the contour equals

```math
-\,i\pi^{2+\eta}\,\frac{\Gamma(2-\eta)}{\prod\Gamma(a_i)}\int d^4\alpha\,\delta\big(1-\textstyle\sum\alpha\big)\,
\prod\alpha_i^{a_i-1}\Big(-\sum_{i<k}\alpha_i\alpha_kx_{ik}^2\Big)^{\eta-2}.
```

*Derivation.* For $`0<\varphi\le\pi/2`$ replace every squared time
difference by $`e^{-2i\varphi}`$ times itself, in the integration variable
and in the external points alike. With $`\mu=e\!\cdot e`$,

```math
Y_i(\varphi)=\mu+|\xi-\xi_i|^2-e^{-2i\varphi}(\tau-t_i)^2 .
```

*Step 1 (a proper cone).* Each $`Y_i(\varphi)`$ is a non-negative
combination of $`1`$ and $`e^{i(\pi-2\varphi)}`$, so all four lie in a closed
cone of opening $`\pi-2\varphi<\pi`$, and
$`|Y_i(\varphi)|\ge\sin\varphi\,(\mu+|x_0-x_i|^2)`$. The integral over real
$`(x_0,e)`$ is absolutely convergent: the singularity at $`x_0=x_i`$,
$`\mu=0`$ is integrable because $`2\operatorname{Re}a_i<4`$, and the decay
at infinity is $`|x|^{-8}`$. For complex powers
$`|Y^{-a}|\le|Y|^{-\operatorname{Re}a}e^{\pi|\operatorname{Im}a|}`$ in the
cone, so every bound below holds with $`\operatorname{Re}a_i`$ and a
constant factor. The Feynman-parameter formula of step 2 holds for
$`\operatorname{Re}a_i>0`$.

*Step 2 (Feynman parameters).* For numbers in a common proper cone,
$`\prod Y_i^{-a_i}=\frac{\Gamma(4)}{\prod\Gamma(a_i)}\int d^4\alpha\,\delta(1-\sum\alpha)\prod\alpha_i^{a_i-1}(\sum\alpha_iY_i)^{-4}`$,
and $`|\sum\alpha_iY_i|\ge\sin\varphi\sum\alpha_i(\mu+|x_0-x_i|^2)`$, so
the double integral converges absolutely and the order can be exchanged.

*Step 3 (completing the square).*
$`\sum\alpha_iY_i=\mu+A_\alpha(\varphi)+|\xi-\bar\xi|^2-e^{-2i\varphi}(\tau-\bar t)^2`$
with $`A_\alpha(\varphi)=-\sum_{i<k}\alpha_i\alpha_kx_{ik}^2(\varphi)`$ and
$`x_{ik}^2(\varphi)=e^{-2i\varphi}(t_i-t_k)^2-|\xi_i-\xi_k|^2`$.

*Step 4 (rotating the time).* Put $`\tau-\bar t=e^{i\psi}\sigma`$ and turn
$`\psi`$ from $`0`$ to $`\varphi-\pi/2`$. The term
$`-e^{-2i\varphi}(\tau-\bar t)^2`$ has argument $`\pi+2\psi-2\varphi`$, which
moves from $`\pi-2\varphi`$ to $`0`$: it stays in the cone, the denominator
never vanishes, and the rotation is allowed. The integral is then Euclidean,
$`\int d^4y\,(c+y^2)^{-4}=\pi^2/(6c^2)`$, with Jacobian $`-ie^{i\varphi}`$.
Integrating the extra dimensions,
$`\frac{\pi^\eta}{\Gamma(\eta)}\int_0^\infty d\mu\,\mu^{\eta-1}(A+\mu)^{-2}=\pi^\eta\Gamma(2-\eta)A^{\eta-2}`$.
Hence, for $`\varphi>0`$,

```math
G(\varphi):=\int d^Dx\prod Y_i(\varphi)^{-a_i}
=-\,ie^{i\varphi}\,\pi^{2+\eta}\frac{\Gamma(2-\eta)}{\prod\Gamma(a_i)}\int d^4\alpha\,\delta\big(1-\textstyle\sum\alpha\big)
\prod\alpha_i^{a_i-1}A_\alpha(\varphi)^{\eta-2}.
\tag{*}
```

Every integral in steps 1 to 4 is absolutely convergent.

*Step 5 (the right side as $`\varphi\to0`$).* With spacelike diagonals
$`\operatorname{Re}A_\alpha(\varphi)\ge A_\alpha(0)=\alpha_1\alpha_3|s|+\alpha_2\alpha_4|t|\ge0`$,
because $`\cos2\varphi\le1`$. Since $`\eta-2<0`$,
$`|A_\alpha(\varphi)|^{\eta-2}\le A_\alpha(0)^{\eta-2}`$, which is integrable
against $`\prod\alpha_i^{a_i-1}`$ for $`\eta>0`$: this is the convergent
regulated Feynman-parameter integral. By dominated convergence the right
side of $`(*)`$ tends to the stated formula.

*Step 6 (the left side as $`\varphi\to0`$).* Three lemmas. Write
$`n=(x_0-x_i,e)`$, $`V=(V_4,V_e)`$ for the displacement in $`D`$ dimensions,
$`|\cdot|`$ for Euclidean norms and $`V\!\cdot n`$ for the Minkowski product;
$`Y_i(\varphi,\lambda)`$ is $`Y_i(\varphi)`$ at the point $`(x_0,e)+i\lambda V`$.
$`J<1`$ is the bound (E) on $`\|\partial V\|`$.

**Lemma 10 (no zeros, and a bound uniform in $`\varphi`$).**

(a) $`\operatorname{Im}\big(e^{i\varphi}Y_i(\varphi,\lambda)\big) =\sin\varphi\,\big(|n|^2-\lambda^2|V|^2\big)-2\lambda\cos\varphi\;V\!\cdot n`$.

(b) $`|V|\le J|n|`$ for every $`i`$.

(c) For $`0<\varphi\le\varphi_0=\delta_0/\big(8((2R+\Delta)^2+v^2)\big)`$,
with $`v`$ the bound on $`|V|`$ of (D), and $`0\le\lambda\le1`$, no
$`Y_i(\varphi,\lambda)`$ vanishes at a point with $`n\ne0`$. (At
$`n=0`$, the cusp $`x_i`$ itself, $`Y_i=0`$ for every $`\lambda`$.)

(d) For $`0\le\varphi\le\varphi_0`$, at $`\lambda=1`$, in the inner zone
with $`|X_i|\le\delta_0`$:
$`|Y_i(\varphi,1)|\ge c_J\max\big(|X_i|,|\operatorname{Im}X_i^{\rm def}|\big)`$
with $`c_J=\tfrac12\min\big(\tfrac14,\tfrac{1-J^2}{16J}\big)`$.

*Proof.* (a) Expand
$`Y=|\vec n+i\lambda\vec V|^2-e^{-2i\varphi}(n_0+i\lambda V_0)^2`$, with
bilinear squares, multiply by $`e^{i\varphi}`$ and take the imaginary part:
the terms in $`\sin\varphi`$ collect to
$`|\vec n|^2-\lambda^2|\vec V|^2+n_0^2-\lambda^2V_0^2`$ and those in
$`\cos\varphi`$ to $`2\lambda(\vec n\!\cdot\!\vec V-n_0V_0)=-2\lambda V\!\cdot n`$.

(b) $`V`$ vanishes at each cusp $`x_i`$: the three frames that contain
$`x_i`$ in their flat triangle have $`V_j(x_i)=0`$, and the fourth is
switched off there. $`\|\partial V\|\le J`$, so
$`|V(x)|=|V(x)-V(x_i)|\le J|x-x_i|`$.

(c) By (a) and (b), if $`V\!\cdot n\le0`$ then
$`\operatorname{Im}(e^{i\varphi}Y)\ge\sin\varphi\,(1-J^2)|n|^2>0`$. Suppose
$`V\!\cdot n>0`$. In the inner and blend zones this happens only where
$`|X_i|\ge\delta_0`$, since near the cone every active field is admissible.
Write $`Y=-X_i^{\lambda}+(1-e^{-2i\varphi})(n_0+i\lambda V_0)^2`$, where
$`X_i^\lambda`$ is the invariant at the displaced point. The first term has
modulus at least $`\delta_0-v^2\ge\delta_0/2`$; the second at most
$`2\varphi(n_0^2+V_0^2)\le2\varphi((2R+\Delta)^2+v^2)\le\delta_0/4`$. So
$`|Y|\ge\delta_0/4`$. In the
outer zone $`V\!\cdot n=-\kappa'(n^2+n\!\cdot u)>0`$ means
$`n^2<-n\!\cdot u`$. Then
$`\operatorname{Re}Y=-(n^2-\lambda^2V^2)+(1-\cos2\varphi)(n_0^2-\lambda^2V_0^2)-2\lambda\sin2\varphi\,n_0V_0`$.
Here $`\Theta>0`$, so $`n_0\ge R/\sqrt{17}-\Delta>0`$ (the past case is the
mirror image). The last two terms are non-negative because
$`V_0=-\kappa'\Theta(n_0+u_0)`$ has the sign opposite to $`n_0`$ and
$`|V_0|<|n_0|`$ by (Q4). For the first, put
$`\varepsilon=\lambda\kappa'\Theta\le\kappa'`$, so that

```math
n^2-\lambda^2V^2=(1-\varepsilon^2)\,n^2-\varepsilon^2\,(2n\!\cdot u+u^2).
```

If $`n\!\cdot u\ge0`$ then $`n^2<-n\!\cdot u\le0`$ and $`u^2>0`$, so this is
negative. If $`n\!\cdot u<0`$ then $`|\vec n||\vec u|>n_0u_0`$, so
$`|\vec n|>n_0(\tau_0-\Delta)/\Delta\ge2n_0`$ by (C0). Hence
$`n^2\le-\tfrac34|\vec n|^2`$ and $`|n\!\cdot u|\le\Delta|\vec n|`$, and the
expression is at most
$`-\tfrac34(1-\varepsilon^2)|\vec n|^2+2\varepsilon^2\Delta|\vec n|`$, which
is negative because $`|\vec n|\ge2n_0`$ and (Q4). So
$`\operatorname{Re}Y>0`$.

(Q4): $`\kappa'(\tau_0+\Delta)<(1-\kappa')(R/\sqrt{17}-\Delta)`$ and
$`2(R/\sqrt{17}-\Delta)>8\kappa'^2\Delta/(3(1-\kappa'^2))`$; the certificate
evaluates it.

(d) Put $`X=X_i`$, $`I=|\operatorname{Im}X_i^{\rm def}|=2|V\!\cdot n|`$; here
$`V\!\cdot n\le0`$. From (a),
$`\operatorname{Im}(e^{i\varphi}Y)\ge\sin\varphi(1-J^2)|n|^2+\cos\varphi\,I`$.
So $`|Y|\ge\cos\varphi\,I\ge\tfrac12I`$. If $`I\ge\tfrac12|X|`$ this is at
least $`\tfrac14|X|`$. Otherwise use
$`\operatorname{Re}(e^{i\varphi}Y)=-\cos\varphi\operatorname{Re}X_i^{\rm def}+\sin\varphi\operatorname{Im}X_i^{\rm def}-4\sin\varphi\,n_0V_0`$.
By Lemma 6, $`|\operatorname{Re}X_i^{\rm def}|\ge|X|-\tfrac\theta2I\ge\tfrac34|X|`$,
and $`|4n_0V_0|\le4J|n|^2`$. If $`4J\sin\varphi|n|^2\le\tfrac18|X|`$ the real
part is at least
$`\tfrac38|X|-\tfrac14|X|\cdot\tfrac12-\tfrac18|X|=\tfrac18|X|`$ in modulus.
If not, $`\sin\varphi|n|^2>|X|/(32J)`$ and the imaginary part is at least
$`(1-J^2)|X|/(32J)`$. $`\blacksquare`$

*Complex powers for $`\lambda>0`$.* The bound
$`|Y^{-a}|\le|Y|^{-\operatorname{Re}a}e^{\pi|\operatorname{Im}a|}`$ of step 1
is for the cone, that is for $`\lambda=0`$. For $`0\le\lambda\le1`$ and
$`0<\varphi\le\varphi_0`$ the arguments are controlled as follows. Where
$`V\!\cdot n\le0`$, $`e^{i\varphi}Y_i`$ stays in the upper half plane by
(a), so $`\arg Y_i\in(-\varphi,\pi-\varphi)`$. Where $`V\!\cdot n>0`$ and
$`r<2R`$, the proof of (c) gives
$`|Y_i+X_i^\lambda|\le\delta_0/4\le\tfrac12|X_i^\lambda|`$, so $`\arg Y_i`$
is within $`\pi/6`$ of $`\arg(-X_i^\lambda)\in[-e,\pi+e]`$ ((D) holds for
the field $`\lambda V`$ with the same $`e`$: Appendix A.9, "The family
$`\lambda V`$"). Where
$`V\!\cdot n>0`$ and $`r\ge2R`$, $`\operatorname{Re}Y_i>0`$. Hence
$`\arg Y_i\in(-\tfrac\pi2,\tfrac{3\pi}2)`$ throughout,

```math
|Y_i^{-a}|\le|Y_i|^{-\operatorname{Re}a}\,e^{(7\pi/6+e)|\operatorname{Im}a|},
```

and $`h=\prod Y_i^{-a_i}`$, with the powers on the branch cut along
$`-i[0,\infty)`$, is single valued and holomorphic on the open set
$`\{Y_i\notin-i[0,\infty)\text{ for all }i\}`$, which contains the image
of $`[0,1]\times\mathbb R^D`$ minus the cusps. At $`\lambda=0`$ this is the
branch of step 1, and the limit $`\varphi\to0`$ at $`\lambda=1`$ is the
branch $`\arg(-X_i^{\rm def})\in[-e,\pi+e]`$ of the proposition.

**Lemma 11 (independence of $`\lambda`$).** For $`0<\varphi\le\varphi_0`$
the integral of $`\prod Y_i^{-a_i}`$ over $`(x_0,e)+i\lambda V`$ does not
depend on $`\lambda\in[0,1]`$.

*Proof.* The integrand is the holomorphic function $`h`$ of the remark
above; at $`\lambda=0`$ the $`Y_i`$ lie in the cone of step 1. The form
$`h\,dz_1\cdots dz_D`$ is closed. The map $`(\lambda,x)\mapsto x+i\lambda V(x)`$ is continuously
differentiable (section 2) and by Lemma 10(c) takes $`[0,1]\times\mathbb R^D`$ into that set. Apply Stokes'
theorem on $`[0,1]\times\{|x|\le\rho\}`$ with a ball of radius $`r`$
removed around each point $`(x_i,0)`$. There $`Y_i`$ vanishes for every
$`\lambda`$, because $`V(x_i)=0`$; the integrand is of order
$`|n|^{-2\operatorname{Re}a_i}`$, the side of the removed tube has area of
order $`r^{D-1}`$ and the form contributes $`|V|\le Jr`$, so that side
contributes $`O(r^{D-2\operatorname{Re}a_i})\to0`$. The difference of the integrals
at $`\lambda=1`$ and $`\lambda=0`$ over the ball is the integral over the
side $`[0,1]\times\{|x|=\rho\}`$. On the side, for fixed $`\varphi>0`$, every
$`|Y_i|\ge c(\varphi)\rho^2`$: where $`V\!\cdot n\le0`$ by Lemma 10(a) and
(b); where $`V\!\cdot n>0`$, either
$`\sin\varphi(1-J^2)|n|^2\ge4\kappa'|n^2|`$ and (a) still gives
$`\tfrac12\sin\varphi(1-J^2)\rho^2`$, or $`|n^2|`$ is at least a multiple of
$`\sin\varphi\,\rho^2`$ and $`|Y|\ge\operatorname{Re}Y\ge\tfrac12|n^2|`$ by
the computation in the proof of (c), the factor $`\tfrac12`$ coming from
the conditions $`\kappa'^2\le\tfrac12`$ and
$`\kappa'^2(2C_b-1)\le\tfrac12`$ of (D) ((Q4) alone gives only
$`\operatorname{Re}Y>0`$). The side has area of order $`\rho^{D-1}`$, the form
contributes a factor $`|V|\le\kappa'(\rho+\tau_0+\Delta)`$, and
$`|h|\le C\rho^{-8}`$. The side integral is of order $`\rho^{D-8}`$ and tends
to zero. For non-integer $`D`$ the statement and its proof are Lemma 15:
the reduced form is $`h\,w^{2\eta-1}dw\wedge d^4z`$ with
$`w=m(1+i\lambda\sigma)`$, and what vanishes is the pulled-back form on
the face $`m=\varepsilon`$, of size $`\varepsilon^{2\eta}`$ (the factor
$`m^{2\eta-1}`$ itself diverges at $`m=0`$ for $`\eta<\tfrac12`$).
$`\blacksquare`$

**Lemma 12 (the limit).** As $`\varphi\to0`$, $`G(\varphi)`$ tends to the
integral of $`\prod(-X_i)^{-a_i}`$ over the contour.

*Proof.* By Lemma 11, $`G(\varphi)`$ equals the integral at $`\lambda=1`$.
There the integrand converges pointwise as $`\varphi\to0`$. It is dominated
uniformly in $`\varphi\le\varphi_0`$: near the cones in the inner zone by
Lemma 10(d), which gives the bound of Lemma 6 with $`c_J`$ in place of
$`\tfrac12`$, so that Lemma 7 holds with a different constant and Lemma 8
(unit powers) or Lemma 8′ (powers $`1\pm p`$, $`|\operatorname{Re}p|<\eta`$)
applies; near the cones in the blend zone, which is compact and contains no
edge, $`V\!\cdot n\le-c_1<0`$: it is continuous and strictly negative
there, by (C1) where $`g>0`$ and at $`r=R`$ by the strict case of (A),
since by (H1) a frame is fully on and its flat triangle lies inside
$`r\le\Delta<R`$. Lemma 10(a) then gives
$`|Y|\ge2\cos\varphi\,c_1`$; away
from the cones in the ball by $`|Y|\ge\delta_0/4`$; and in the outer zone
as in Lemma 9, in three cases. If $`|n^2|<\omega r`$ then $`\Theta=1`$ and
$`n^2+n\!\cdot u\ge\tfrac12c_ur`$, so $`V\!\cdot n<0`$ and Lemma 10(a)
gives $`|Y|\ge\cos\varphi\,\kappa'c_ur`$. If $`n^2\le-\omega r`$ then
$`\operatorname{Re}Y\ge\tfrac12|n^2|`$: the computation in the proof of
Lemma 10(c) uses $`n^2<0`$ but not the sign of $`V\!\cdot n`$, with the
factor $`\tfrac12`$ from $`\kappa'^2\le\tfrac12`$ and
$`\kappa'^2(2C_b-1)\le\tfrac12`$ of (D); and where $`\Theta=0`$, $`V=0`$
and $`\operatorname{Re}Y=|n^2|+(1-\cos2\varphi)n_0^2`$. If
$`n^2\ge\omega r`$ then $`\Theta=1`$ by the argument of (C2), $`n`$ and
$`u`$ are timelike with the same orientation, so
$`V\!\cdot n\le-\kappa'n^2`$ and Lemma 10(a) gives
$`|Y|\ge2\cos\varphi\,\kappa'n^2`$. Hence
$`|Y|\ge c\,\kappa'\max(r,|n^2|)`$, the bound of Lemma 9, uniformly in
$`\varphi\le\varphi_0`$. (An earlier version gave for this zone the bound
$`\cos\varphi\cdot2\kappa'|n^2+n\!\cdot u|`$ where $`V\!\cdot n\le0`$,
which vanishes on the surface $`n^2+n\!\cdot u=0`$ and in the wedge
$`\Theta=0`$ and so does not reproduce Lemma 9; a review found this.) The
factor from complex powers is bounded by the remark before Lemma 11, and
the Jacobian by $`(1+J)^D`$. The dominating function is integrable by
section 10. $`\blacksquare`$

Steps 5 and 6 give the proposition. $`\blacksquare`$

*Timelike diagonal.* With $`s>0`$, $`A_\alpha(0)`$ vanishes inside the
simplex and the dominated-convergence argument of step 5 does not apply.
Lemma 14 of section 12 replaces it: the limit exists and is the
Mellin–Barnes form at $`s\to s-i0`$. Step 6 does not use the sign of the
diagonals.

*Numerical checks.*

| Check | Result |
| --- | --- |
| $`\vert Y_i\vert \ge\sin\varphi(\mu+\vert x_0-x_i\vert ^2)`$, $`0\le\arg Y_i\le\pi-2\varphi`$ | holds at 24 000 points, three angles |
| Both sides of $`(*)`$ at $`\varphi=\pi/2`$, $`\mu=0.5`$, unit powers | $`1.4317\pm0.0008`$ against $`1.43230`$ |
| Both sides at $`\varphi=1`$, unit powers | $`1.0225-1.3751i`$ against $`1.0235-1.3763i`$ |
| Both sides at $`\varphi=1`$, powers $`(1.2,0.8,1.2,0.8)`$ | $`1.1356-1.4812i`$ against $`1.1364-1.4820i`$ |
| Right side at $`\varphi=0.1,0.01,0.001`$, fixed $`\mu>0`$ | approaches the Minkowski formula linearly (after the integral over $`\mu`$ the approach is like $`\varphi^\eta`$) |
| Lemma 10(a), relative error of the identity | $`6\times10^{-12}`$ |
| Lemma 10(b), largest $`\vert V\vert /\vert n\vert `$ | 0.0032, against $`J=0.30`$ |
| Lemma 10(c), smallest $`\vert Y_i\vert /(\sin\varphi\vert n\vert ^2)`$, also for $`\varphi`$ up to 0.3 | 1.00 |
| Lemma 10(d), smallest $`\vert Y_i\vert /\max(\vert X_i\vert ,\vert \operatorname{Im}X_i^{\rm def}\vert )`$ | 1.00, against $`c_J=0.095`$ |

The left side of $`(*)`$ is a four-dimensional quasi-Monte Carlo integral at
fixed $`\mu`$; the agreement is within its error. The checks of Lemma 10 are
in $`4+1`$ dimensions, in all three kinematic regions.

**Feynman parameters to Mellin–Barnes.** The Feynman-parameter integral for
$`z^p`$ (powers $`1\pm p`$) is evaluated directly, as three nested
one-dimensional integrals, and compared with the one-fold Mellin–Barnes
integral used in GATE_6_FUNCTIONAL and in Lemma 4:

| $`p`$ | $`\eta`$ | $`s/t`$ | Feynman parameters | Mellin–Barnes |
| --- | --- | --- | --- | --- |
| 0.2 | 0.4 | 1 | 3.520361875 | 3.520361876 |
| $`-0.3`$ | 0.3 | 2.5 | 3.893274… | 3.893274816 |
| 0 | 0.25 | 1 | 4.004157042 | 4.004157043 |

They agree to $`10^{-7}`$ or better, normalisation included.

So the regulated integral on the contour equals the Mellin–Barnes form.

## 12. Three remaining steps

### A. Feynman parameters to Mellin–Barnes

**Lemma 13.** Let $`a_1=a_3=1+p`$, $`a_2=a_4=1-p`$ with
$`|\operatorname{Re}p|<1`$, $`0<\eta<1-|\operatorname{Re}p|`$, and let
$`S,T`$ be non-zero complex numbers with $`|\arg S-\arg T|<\pi`$. Then

```math
\int d^4\alpha\,\delta\big(1-\textstyle\sum\alpha\big)\prod\alpha_i^{a_i-1}
\big(\alpha_1\alpha_3S+\alpha_2\alpha_4T\big)^{\eta-2}
=\frac{1}{\Gamma(2-\eta)\Gamma(2\eta)}\int\frac{dw}{2\pi i}\,
\Gamma(-w)\Gamma(2-\eta+w)\,\Gamma(1+p+w)^2\,\Gamma(-1-p+\eta-w)^2\,S^{w}T^{\eta-2-w},
```

the contour being $`\operatorname{Re}w=-1-\operatorname{Re}p+\eta/2`$. With
the prefactor $`\Gamma(2-\eta)/\prod\Gamma(a_i)`$ this is the Mellin–Barnes
form of GATE_6_FUNCTIONAL with $`\epsilon=-\eta`$.

*Proof.* Fix $`0<c<\lambda`$ and put $`f(v)=e^{cv}(1+e^v)^{-\lambda}`$ for
real $`v`$. It is continuous, bounded and integrable, and the Beta integral
gives its Fourier transform:

```math
\hat f(y)=\int_{-\infty}^\infty f(v)e^{iyv}dv
=\int_0^\infty x^{c+iy-1}(1+x)^{-\lambda}dx=\frac{\Gamma(c+iy)\Gamma(\lambda-c-iy)}{\Gamma(\lambda)} ,
```

which is integrable in $`y`$ by the product bounds of section 7.

*Inversion, proved directly.* For $`\delta>0`$, by Fubini (the integrand is
absolutely integrable) and the Gaussian integral
$`\int e^{-\delta y^2}e^{iyx}dy=\sqrt{\pi/\delta}\,e^{-x^2/4\delta}`$,

```math
\frac1{2\pi}\int\hat f(y)e^{-iyv}e^{-\delta y^2}dy
=\int f(u)\,\frac{e^{-(u-v)^2/4\delta}}{\sqrt{4\pi\delta}}\,du .
```

As $`\delta\to0`$ the left side tends to
$`\frac1{2\pi}\int\hat f(y)e^{-iyv}dy`$ by dominated convergence, since
$`\hat f`$ is integrable. The right side is an average of $`f`$ against a
probability density that concentrates at $`v`$, and tends to $`f(v)`$
because $`f`$ is continuous and bounded. Hence
$`f(v)=\frac1{2\pi}\int\hat f(y)e^{-iyv}dy`$.

With $`e^v=A/B`$ and $`w=-c-iy`$ this reads

```math
(A+B)^{-\lambda}=\frac{1}{\Gamma(\lambda)}\int\frac{dw}{2\pi i}\,\Gamma(-w)\Gamma(\lambda+w)\,A^{w}B^{-\lambda-w},
\qquad-\lambda<\operatorname{Re}w<0,
```

for $`A,B>0`$. Both sides are analytic in $`A/B`$ on
$`|\arg(A/B)|<\pi`$: the right side converges there because
$`|\Gamma(-w)\Gamma(\lambda+w)|`$ decays like $`e^{-\pi|\operatorname{Im}w|}`$
while $`|A^wB^{-\lambda-w}|`$ grows at most like
$`e^{|\arg(A/B)||\operatorname{Im}w|}`$. So the formula holds for
$`|\arg(A/B)|<\pi`$.

Apply it with $`A=\alpha_1\alpha_3S`$, $`B=\alpha_2\alpha_4T`$,
$`\lambda=2-\eta`$. The parameter integral becomes a Dirichlet integral with
exponents $`b_1=b_3=1+p+w`$ and $`b_2=b_4=-1-p+\eta-w`$, whose sum is
$`2\eta`$:

```math
\int d^4\alpha\,\delta\big(1-\textstyle\sum\alpha\big)\prod\alpha_i^{b_i-1}
=\frac{\Gamma(1+p+w)^2\,\Gamma(-1-p+\eta-w)^2}{\Gamma(2\eta)} .
```

On the contour all four exponents have real part $`\eta/2>0`$, and
$`-(2-\eta)<\operatorname{Re}w<0`$ because
$`|\operatorname{Re}p|<1-\eta/2`$, which the hypothesis
$`\eta<1-|\operatorname{Re}p|`$ implies. The
exchange of the $`w`$ and $`\alpha`$ integrals is justified by absolute
convergence: the modulus of the $`\alpha`$ integrand is a Dirichlet
integrand with real exponents $`\eta/2`$, independent of
$`\operatorname{Im}w`$ apart from the factor
$`e^{|\arg(S/T)||\operatorname{Im}w|}`$, which the decay
$`e^{-\pi|\operatorname{Im}w|}`$ dominates. $`\blacksquare`$

The numerical agreement of the two forms to $`10^{-7}`$ (section 11) is now a
check of this lemma, not a substitute for it.

**Continuity up to $`|\arg(S/T)|=\pi`$.** On the contour the two Dirichlet
Gamma functions add a further decay: by the product bounds of section 7,
$`|\Gamma(\eta/2+iy)|^4\le Ce^{-2\pi|y|}(1+|y|)^{6}(\eta^2/4+y^2)^{-2}`$
(Stirling's bound gives the exponent $`2+2\eta`$ in place of 6; either serves).
The whole integrand therefore decays like $`e^{-3\pi|y|}`$ against a growth
$`e^{|\arg(S/T)||y|}`$. The Mellin–Barnes integral converges absolutely for
$`|\arg(S/T)|<3\pi`$ and is analytic there; in particular it is continuous
at $`|\arg(S/T)|=\pi`$, where the parameter integral itself is singular.

### B. The timelike diagonal

Let $`s>0`$, $`t<0`$. Work in the gauge $`\alpha_2+\alpha_4=1`$. This is
allowed for the homogenised integrand
$`\prod\alpha_i^{a_i-1}(\sum\alpha)^{-2\eta}A_\alpha^{\eta-2}`$, which is
homogeneous of degree $`-4`$ and equals the integrand of $`(*)`$ on
$`\sum\alpha=1`$; in the new gauge the factor
$`(\sum\alpha)^{-2\eta}=(1+\alpha_1+\alpha_3)^{-2\eta}`$ is part of the
integrand. Put $`X=\alpha_2\alpha_4`$. For $`\varphi>0`$,

```math
A_\alpha(\varphi)=A_\alpha(0)+\zeta\,Q_\alpha,\qquad
A_\alpha(0)=-s\,\alpha_1\alpha_3+|t|\,X,\qquad
Q_\alpha=\sum_{i<k}\alpha_i\alpha_k(t_i-t_k)^2,\qquad
\zeta=1-e^{-2i\varphi},
```

and $`\arg\zeta=\pi/2-\varphi`$. $`A_\alpha(0)`$ changes sign inside the
domain.

**Lemma 14.** As $`\varphi\to0`$ the right side of $`(*)`$ tends to the
Mellin–Barnes form of Lemma 13 at $`S=s\,e^{i\pi}`$, $`T=|t|`$, that is at
$`s\to s-i0`$.

*Proof.* $`Q_\alpha`$ is linear in $`\alpha_1`$: $`Q_\alpha=\alpha_1Q_1+Q_0`$
with $`Q_1>0`$, $`Q_0\ge0`$ independent of $`\alpha_1`$. Hence
$`A_\alpha(\varphi)=b_0-\alpha_1b_1`$ with $`b_0=|t|X+\zeta Q_0`$,
$`b_1=s\alpha_3-\zeta Q_1`$. Rotate the $`\alpha_1`$ contour:
$`\alpha_1=re^{-i\gamma}`$, $`0<\gamma<\pi/4`$. Then

```math
A_\alpha(\varphi)=|t|X+\zeta Q_0+r\,s\,\alpha_3\,e^{i(\pi-\gamma)}+r\,\zeta\,Q_1e^{-i\gamma}.
```

For $`\varphi\le\pi/4`$ the four terms have arguments $`0`$,
$`\pi/2-\varphi`$, $`\pi-\gamma`$ and $`\pi/2-\varphi-\gamma`$, all in
$`[0,\pi-\gamma]`$: a cone of opening less than $`\pi`$. Therefore

```math
|A_\alpha(\varphi)|\ \ge\ \sin(\gamma/2)\,\big(|t|X+r\,s\,\alpha_3\big),
```

uniformly in $`\varphi\in[0,\pi/4]`$. The rotation is legitimate for
$`\varphi>0`$: at every intermediate angle $`\gamma'\in[0,\gamma]`$ the four
terms have arguments in $`[0,\pi]`$ and the term $`r\zeta Q_1e^{-i\gamma'}`$
has a strictly positive imaginary part ($`Q_1>0`$ because the two ends of
the timelike diagonal have different times), so $`A_\alpha`$ does not
vanish; the weight $`\alpha_1^{p}(1+\alpha_1+\alpha_3)^{-2\eta}`$ is analytic in the
sector, and the integrand decays like $`r^{\operatorname{Re}p-2-\eta}`$ at
infinity and is $`O(r^{\operatorname{Re}p})`$ at the origin, so the small
arc contributes $`O(r^{\operatorname{Re}p+1})`$.

On the rotated contour the integrand converges pointwise as $`\varphi\to0`$
and is dominated by $`\sin(\gamma/2)^{\eta-2}`$ times the integrand of the
spacelike case with $`|s|`$ in place of $`-s`$, which is integrable for
$`\eta>0`$. So the limit is the integral of
$`\prod\alpha_i^{a_i-1}(1+\alpha_1+\alpha_3)^{-2\eta}(|t|X-s\alpha_1\alpha_3)^{\eta-2}`$
over the rotated contour.

The same rotation applied to the two-term integral of Lemma 13 with
$`S=se^{i\theta}`$, $`\theta<\pi`$, is legitimate for the same reason, and
by the same domination its limit as $`\theta\to\pi`$ is that same rotated
integral. By Lemma 13 and the continuity statement after it, that limit is
the Mellin–Barnes form at $`\theta=\pi`$. $`\blacksquare`$

With Lemmas 10 to 12, which do not use the sign of the diagonals,
Proposition 8 holds in all three regions, the right side being read at
$`s\to s-i0`$ or $`t\to t-i0`$ when that diagonal is timelike.

Numerically, at $`S/T=e^{i\pi}`$, $`p=0.2`$, $`\eta=0.4`$: the rotated
parameter integral is $`2.99934861+2.42990491i`$ with $`\gamma=0.5`$ and
$`2.99934849+2.42990482i`$ with $`\gamma=0.9`$; the Mellin–Barnes form is
$`2.99934849+2.42990482i`$. At $`S/T=2.5\,e^{i\pi}`$, $`p=-0.3`$,
$`\eta=0.3`$ they agree to $`2\times10^{-9}`$. The Mellin–Barnes form at
$`\theta=\pi-0.1,\pi-0.01,\pi-0.001`$ approaches its value at $`\pi`$
linearly. The imaginary part is the absorptive part that appears when a
diagonal is timelike.

### C. Non-integer dimension

For integer $`k`$ the integrand and the displacement are invariant under
rotations of $`e\in\mathbb R^k`$: $`V_4`$ depends on $`e`$ only through
$`m=|e|`$, and $`V_e=\sigma(x_0,m)\,e`$ with

```math
\sigma=(1-g)\,\nu\sum_jm_j-g\,\kappa'(\Theta_++\Theta_-),\qquad|\sigma|\le\max(4\nu,\kappa').
```

The map $`e\mapsto e(1+i\lambda\sigma)`$ preserves rays, so the integral over
$`e`$ reduces to one over $`m`$:

```math
\int d^ke\,(\cdots)=\frac{2\pi^{k/2}}{\Gamma(k/2)}\int_0^\infty(\cdots)\,w^{k-1}\,dw,
\qquad w=m\,(1+i\lambda\sigma).
```

In detail: at a point with $`e=(m,0,\dots,0)`$ the Jacobian of
$`(V_4,\sigma e)`$ is the direct sum of the $`5\times5`$ Jacobian of
$`(V_4,\sigma m)`$ in $`(x_0,m)`$ and $`\sigma`$ times the unit matrix of
size $`k-1`$, so
$`\det_{4+k}(1+i\lambda\partial V)=(1+i\lambda\sigma)^{k-1}\det_5(1+i\lambda\partial V^{(1)})`$,
and $`d^4z\wedge d^ke`$ pulls back to $`w^{k-1}dw\wedge d^4z`$ times the
area form of the unit sphere (Appendix A, Lemma A.8).

**Definition.** For $`k=2\eta`$ the regulated integral over the contour is
the integral of the holomorphic five-form

```math
\Omega=\frac{2\pi^{\eta}}{\Gamma(\eta)}\;h(z,w)\;w^{2\eta-1}\,dw\wedge dz_1\wedge\cdots\wedge dz_4
```

over the image of $`(x_0,m)\mapsto(x_0+i\lambda V_4,\ m(1+i\lambda\sigma))`$ at
$`\lambda=1`$, where $`h`$ is the integrand with $`e\!\cdot e`$ replaced by
$`w^2`$ and $`w^{2\eta-1}`$ is the principal power on $`\operatorname{Re}w>0`$.
For integer $`k`$ it is the $`D`$-dimensional integral over the contour
(Appendix A, Lemma A.8) whenever that converges absolutely, for instance
for $`\prod Y_i^{-a_i}`$ at $`\varphi>0`$; at $`\varphi=0`$ the integral
over the contour converges absolutely only for $`0<\eta<\tfrac12`$
(section 10).

**Lemma 15.** For $`0<\varphi\le\varphi_0`$ and $`0<\eta<\tfrac12`$ the
integral of $`\Omega`$ does not depend on $`\lambda\in[0,1]`$.

*Proof.* $`\Omega`$ is a holomorphic form of top degree on the open set
$`\{\operatorname{Re}w>0,\ Y_i\ne0\}`$ of $`\mathbb C^5`$, hence closed, and
by Lemma 10(c), which was proved for points $`(x_0,e)`$ and uses $`e`$ only
through $`m`$, the map takes $`[0,1]\times\mathbb R^4\times(0,\infty)`$ into
that set; $`\operatorname{Re}w=m>0`$ because $`\sigma`$ is real. Apply
Stokes' theorem on
$`[0,1]\times\{|x_0|\le\rho\}\times[\varepsilon,M]`$. The boundary consists
of the two ends $`\lambda=0,1`$ and three sides.

- $`|x_0|=\rho`$: as in Lemma 11, $`|h|\le C(\rho^2+m^2)^{-4}`$ for fixed
  $`\varphi>0`$, and the form contributes $`|V|\le\kappa'(\rho+m+\tau_0+\Delta)`$,
  so the side is at most
  $`C\rho^{3}\,\kappa'\int_0^\infty m^{2\eta-1}(\rho+m)(\rho^2+m^2)^{-4}dm=O(\rho^{2\eta-4})`$.
- $`m=M`$: at most $`C\,M^{2\eta-1}\,\kappa'\int d^4x\,(|x|+M)(|x|^2+M^2)^{-4}=O(M^{2\eta-4})`$.
- $`m=\varepsilon`$: on this side $`dw=i\varepsilon(\sigma\,d\lambda+\lambda\,d\sigma)`$,
  so the form is at most
  $`C\varepsilon^{2\eta-1}\cdot\varepsilon\,(|\sigma|+|\nabla\sigma||V_4|)\,|h|`$.
  The factor in brackets is bounded: $`|\sigma|\le\max(4\nu,\kappa')`$, and
  $`|\nabla\sigma||V_4|\le[\tfrac3{2R}(4\nu+\kappa')+12\nu(2R+\Delta)/\delta_0+7.5\kappa'/R]\,v`$
  for $`r\le2R`$ and $`\le7.5\kappa'^2(1+\tau_0/(2R))`$ for $`r\ge2R`$, by the
  gradient bounds of (E).
  For $`\varphi>0`$, $`|h|\le C\prod_i|x_0-x_i|^{-2a_i}`$ near the cusps by
  Lemma 10, which is integrable in four dimensions because $`2a_i<4`$, and
  $`|h|\le C|x|^{-8}`$ at infinity. The side is $`O(\varepsilon^{2\eta})`$.

All three tend to zero as $`\rho,M\to\infty`$ and $`\varepsilon\to0`$.
$`\blacksquare`$

Lemma 12 then applies with the same dominating function: on the contour
$`|w^{2\eta-1}|\le m^{2\eta-1}`$, and $`m^{2\eta-1}dm`$ is the transverse
measure already used in section 10. The
test `test_extended_field_is_radial_in_the_extra_dimensions` checks the
rotation invariance and that $`|\sigma|<0.01`$.

### D. A direct numerical integral over the contour

Everything above reaches the Mellin–Barnes form by proof; the contour
itself is never integrated over. With a displacement of order $`10^{-8}`$
the integrand is within $`10^{-7}`$ of a singular one on four cones, and
sampling it in position space is hopeless. Earlier versions of this
document therefore said that a direct numerical integral was out of
reach. Organised as follows it can be done, for spacelike diagonals
(`src/geocusp/contour_integral.py`).

*Reduction to four variables.* The square lies in the hyperplane
$`y=0`$, and the field is equivariant under rotations of $`(y,e)`$: its
components along $`y`$ and $`e`$ are $`\sigma y`$ and $`\sigma e`$ with the
same $`\sigma`$, and $`V`$ and $`\sigma`$ depend on $`(y,e)`$ through
$`\rho^2=y^2+e\!\cdot\!e`$ only. The reduction of Appendix A.9, with $`y`$
counted among the extra coordinates, gives the formula below. (Appendix
A.9 covers integer $`k`$. For $`k=2\eta`$ this is the definition of 12 C
after $`(y,m)=\rho(\cos\theta,\sin\theta)`$:
$`dz_y\wedge dw=W\,dW\wedge d\theta`$ and
$`\Omega_{2\eta}\int_0^\pi\sin^{2\eta-1}\theta\,d\theta=\Omega_{1+2\eta}`$.)

```math
\int d^Dx_0\,h=\Omega\int dt\,dx\,dz\int_0^\infty d\rho\;\rho^{2\eta}\,(1+i\sigma)^{2\eta}\,{\det}_4\;h,
\qquad\Omega=\frac{2\pi^{(1+2\eta)/2}}{\Gamma\big(\tfrac{1+2\eta}{2}\big)},
```

where $`\det_4`$ is the Jacobian of
$`(t,x,z,\rho)\mapsto(t+iV_t,\,x+iV_x,\,z+iV_z,\,\rho(1+i\sigma))`$ and
$`h`$ is evaluated at the displaced point. The reduced field agrees with
`field_extended` to $`10^{-14}`$, and $`\det_5=(1+i\sigma)\det_4`$ to the
accuracy of the differences.

*The time integral first.* At fixed $`(x,z,\rho)`$ the four invariants
vanish close to the eight real points $`t_i\pm r_i`$, $`r_i`$ the distance
in $`(x,z,\rho)`$ to the cusp $`x_i`$. They cut the line into seven
intervals and two half-lines. On an interval $`(a,b)`$ put
$`t=a+(b-a)/(1+e^{-2u})`$. A zero of an invariant at distance $`w`$ from
the real line is then a feature of unit width near
$`u=\tfrac12\log(w/(b-a))`$, however small $`w`$ is, and the trapezoidal
rule in $`u`$ would converge geometrically for an analytic integrand; on
the half-lines $`t=b+e^v`$ does the same. The field is only $`C^1`$, the
Jacobian has kinks, and the error stays near $`10^{-6}`$ of a single
residue for steps from 0.2 to 0.025. With step 0.1 and $`|u|\le18`$ that
is below $`2\times10^{-3}`$ of the integral on the twelve test lines;
single lines of a large sample change by up to 60 per cent when the step
is halved, the total by $`3\times10^{-7}`$. The Jacobian is a forward
difference of the field; it agrees to $`3\times10^{-8}`$ with the exact
derivatives from automatic differentiation (JAX, `jacobian_autodiff`).

Call the result $`G(x,z,\rho)`$. It is not the residue sum of the integrand
with $`-i0`$ on the real line: the two differ by derivatives of $`V`$
times single residues, and the residues can be a thousand times their
sum. On most lines the difference is below $`10^{-3}`$; on one of twelve
test lines, where two zeros on the same side are 0.006 apart, it is 34
per cent, and stable under refinement. Only the integral over all lines
is the same. The five runs below do not resolve that difference: their
statistical errors are $`10^{-3}`$, and the displacement changes a total
by far less. What those runs test is the reduction and its
normalisation, that the contour as implemented passes every zero on the
Feynman side, and the equality of that integral with $`N_\eta`$.

*A paired comparison for the displacement.* The displacement and its
Jacobian can be tested all the same, by integrating the same lines three
ways and averaging only the differences, so that the sampling error
cancels (`paired_comparison`): over the contour with its Jacobian; over
the contour without the Jacobian; and as the residue sum with $`-i0`$. If
the contour is admissible the first and the third have the same integral
over all lines, and the second does not. With 12 800 lines at
$`\eta=0.45`$, lines at least $`3\times10^{-3}`$ from the edges and their
prolongations, and the frame-field constants $`\kappa,\nu`$ multiplied by
a factor:

| Factor | Certificate | Contour minus residue sum, relative | Without the Jacobian, relative |
| --- | --- | --- | --- |
| 1 | passes | $`(-1.8-4.2i)\times10^{-6}\pm3.5\times10^{-6}`$ | $`-1.7\times10^{-4}\pm3.0\times10^{-5}`$ |
| 100 | fails | $`(-0.1-2.9i)\times10^{-4}\pm3.8\times10^{-4}`$ | $`-1.5\times10^{-2}\pm2.7\times10^{-3}`$ |
| 1000 | fails | $`(0.2+1.8i)\times10^{-3}\pm2.2\times10^{-3}`$ | $`-5.2\times10^{-2}\pm1.0\times10^{-2}`$ |
| 3000 | fails | $`(-0.1+2.9i)\times10^{-3}\pm2.6\times10^{-3}`$ | $`-7.7\times10^{-2}\pm1.2\times10^{-2}`$ |

At the certified constants the integral over the contour equals the
residue sum to $`4\times10^{-6}`$, and the Jacobian is resolved: without
it the total is off by $`1.7\times10^{-4}`$, more than five standard
errors. With the displacement a thousand times larger the Jacobian
changes the total by 5 per cent, and with it the integral is unchanged
within the error. The larger factors are outside the certificate (its
conditions are sufficient, not necessary) and are a numerical
observation only.

*The other three variables.* A zero at $`t_i+r_i`$ and one at
$`t_j-r_j`$ lie on opposite sides of the path. They meet where
$`r_i+r_j=t_j-t_i`$, which needs $`x_j-x_i`$ timelike or null. With both
diagonals spacelike that happens only for adjacent cusps, on the edge
between them. So $`G`$ is smooth away from the four edges, and next to the
edge between $`x_i`$ and $`x_{i+1}`$, by the residue of the two zeros that
pinch,

```math
G\simeq-\,\frac{i\pi}{L\,\rho_\perp^{2}\,X_kX_l},
```

where $`\rho_\perp`$ is the distance to the edge in $`(x,z,\rho)`$,
$`L`$ the length of the edge in time, and $`X_k,X_l`$ the other two
invariants at the foot of the perpendicular. This is the collinear
singularity, integrable against $`\rho_\perp^{1+2\eta}d\rho_\perp`$ only
because $`\eta>0`$. Computed with the contour in 40-digit arithmetic,
$`\rho_\perp^2G`$ equals $`-i\pi/(LX_kX_l)`$ to five digits at
$`\rho_\perp=10^{-5}`$ and to seven at $`10^{-7}`$ (first figure
below).
The integral over $`(x,z,\rho)`$ is done by importance sampling, with one
channel for each edge (distance with density $`r^{2\eta-1}`$ or
$`r^{2\eta-1}\log(1/r)`$, position along the edge uniform or
logarithmic at either cusp) and one channel for the rest, on scrambled
Sobol points. The sampling densities reproduce known integrals within
their statistical errors of about $`10^{-3}`$, also for a function
concentrated at an edge or at a cusp. The error is the spread of
independent randomisations.

*Precision: three arithmetics.* Next to an edge the zeros are about
$`\nu\rho_\perp^2/2r`$ from the real line. That is below the spacing of
float64 numbers for $`\rho_\perp<10^{-4}`$, where float64 returns a wrong
$`G`$, and below that of 80-bit numbers for $`\rho_\perp<10^{-6}`$. So
lines at least $`3\times10^{-3}`$ from every edge and from its
prolongation beyond the cusps are computed in float64, lines between $`3\times10^{-6}`$ and $`3\times10^{-3}`$ in
80-bit arithmetic, and lines closer than $`3\times10^{-6}`$ in 40-digit
arithmetic with the field of `geocusp.contour_mp`, whose edges are null
to the working precision (the thresholds scale with $`\nu^{-1/2}`$). The
last group matters: the float64 square is light-like only to $`10^{-16}`$,
so below $`\rho_\perp\approx10^{-8}`$ the float64 contour is not the
contour. Lines closer than $`10^{-6}`$ are few, 3 in 204 800 at
$`\eta=0.45`$ and 38 in 61 440 at $`\eta=0.3`$, but at $`\eta=0.3`$ they
carry $`2\times10^{-3}`$ of the total. A first run at $`\eta=0.3`$ that
left them to 80-bit arithmetic gave $`4.460-0.040i\pm0.045`$: a spurious
imaginary part and an inflated error, both from those 38 lines. With
them in 40 digits the same sample gives the fourth row below.

![The time integral next to an edge in three arithmetics](figures/collinear_law.png)

*Results.* The quantity is $`\eta^2st\,I_\eta[z^p]`$ with the measure
$`d^Dx_0/(-i\pi^{D/2})`$ in units $`|t|=1`$, to be compared with
$`N_\eta(p;s/t)`$ from the Mellin–Barnes form (the Feynman-parameter
integral gives the same digits).

| Contour, angle | $`\eta`$ | Weight | Lines | Direct integral over the contour | Proved value |
| --- | --- | --- | --- | --- | --- |
| default, 1.1 | 0.45 | 1 | 204 800 | $`2.84891+0.00001i\pm0.00152`$ | 2.850891 |
| default, 1.1 | 0.45 | $`z^{0.2}`$ | 122 880 | $`2.66408-0.00015i\pm0.00255`$ | 2.662357 |
| default, 1.1 | 0.45 | $`z^{0.1+0.4i}`$ | 122 880 | $`3.35902-0.43157i\pm0.00201`$ | $`3.362320-0.431414i`$ |
| tuned, 2.0 | 0.3 | 1 | 61 440 | $`4.45219+0.00001i\pm0.00595`$ | 4.452931 |
| default, 1.1 | 0.45 | $`\log^2z+\pi^2`$ | 122 880 | $`21.1779+0.0041i\pm0.0172`$ | 21.147209 |

The differences are 1.3, 0.7, 1.6, 0.1 and 1.8 standard errors, and
between $`2\times10^{-4}`$ and $`1.5\times10^{-3}`$ of the value; errors
estimated from 6 to 24 randomisations are themselves uncertain by 15 to
30 per cent. The
complex power tests the phase of $`z`$ on the contour: $`|z^p|`$ varies by
$`e^{-0.4\arg z}`$ with $`\arg z`$ between $`-2\pi`$ and $`2\pi`$. The
last row is the benchmark weight $`\bar F^{(1)}`$ itself, with
$`\log z=\log(s/t)+\sum_i\pm\log(-X_i)`$ on the contour; its proved
value is $`\partial_p^2N_\eta+\pi^2N_\eta`$ at $`p=0`$. It was run in two
batches of twelve randomisations, which gave $`21.1996\pm0.0239`$ and
$`21.1563\pm0.0241`$; the first alone is 2.2 standard errors high. The
second batch was run because of that, after the first was seen; both are
in the row and nothing was discarded. The proved values of the first
four rows are also enclosed rigorously by Arb ball arithmetic
(`geocusp.rigorous`, to $`10^{-24}`$) and agree with the quadrature in all
digits. Rows 1 to 3 were computed with a prototype of the module: time
step 0.15 in rows 2 and 3, and lines closer than $`10^{-6}`$ to an edge in
80-bit arithmetic, which is unreliable there (3 lines in row 1). The last
two rows were computed with the module in the repository, before lines
next to the prolongation of an edge were moved to higher precision; a
review found that change to alter the totals by less than $`10^{-6}`$.
Replicate values are in `docs/data/direct_integral_runs.json`.

![The five runs against the proved values](figures/direct_integral.png)

*What it shows, and what it does not.* In five runs (the weight 1 at two
squares, with $`\eta=0.45`$ and $`0.3`$; $`z^{0.2}`$, $`z^{0.1+0.4i}`$ and
$`\bar F^{(1)}`$ at the first square only) the integral of the actual
integrand over the contour as implemented is the proved value to about
$`10^{-3}`$. It is a check on the chain from Proposition 7 to Lemma 14 as
a whole, with a statistical error, and not a proof. A separate review
re-derived the reduction and the normalisation, checked every sampling
density against closed forms, reproduced line integrals with its own
quadrature and the table from the replicate values, and ran three
samples of its own (within 0.4, 1.5 and 0.7 standard errors). Its
corrections are in the text above. It has
not been done with a timelike diagonal: there a zero from above and one
from below also meet on an ellipsoid with the two timelike-separated
cusps as foci, $`G`$ is not integrable in modulus across it except
through the displacement, and importance sampling in $`(x,z,\rho)`$ is
not enough. Nor has it been done near the degenerate squares, or for
$`\bar F^{(2)}`$.

```bash
PYTHONPATH=src pytest -q tests/test_contour_integral.py                           # about one minute
PYTHONPATH=src python -m geocusp.solver direct --lines 4096 --replicates 10 --processes 10
PYTHONPATH=src python -m geocusp.solver direct --logs 9.8696044 0 1 --lines 1024 --replicates 12 --processes 12
PYTHONPATH=src python -m geocusp.solver paired --scale 1000 --lines 256 --replicates 10 --processes 10
PYTHONPATH=src python scripts/make_gate6_figures.py                               # the six figures of the Gate 6 documents
```

## 13. What remains

**Reviews.** An internal review of this document found gaps, which are
repaired above: absolute integrability for the powers $`1\pm p`$ (Lemma 8′,
and the restriction $`|\operatorname{Re}p|<\eta`$), complex powers in
Proposition 8, the outer zone in Lemma 10(c), the excision of the cusp
points in Lemma 11, the blend zone in Lemma 12, and the phase bound with a
timelike diagonal (Lemma Q). Later reviews, each a separate automated pass
with its own high-precision implementation of the field, went through the
document part by part.

- *The statements used by GATE_6_PHASE.* Lemma 5, Lemma 6, (H1), (C1),
  (C2), (D), Proposition 6(3) and $`|V_{\rm in}|^2\le3\mu I_{\rm in}`$ were
  re-derived from the definitions and tested at 90 digits on seven
  squares. All hold. The written arguments for (D) in the outer zone and
  for Proposition 6(3) away from the cones were incomplete and are
  completed above; the first added a line to the certificate.
- *Sections 11 and 12, with sections 6 and 7 and steps A to D of
  GATE_6_BOUNDS.* Every step was re-derived by hand; formula $`(*)`$,
  Lemma 13 and the boundary value of Lemma 14 were checked with
  independent code. Correct in substance. Corrected: the outer zone in
  Lemma 12, where the bound given vanished on a surface and did not
  reproduce Lemma 9; complex powers at $`\lambda>0`$ (the remark before
  Lemma 11); the range of exponents for step 5 of Proposition 8; the last
  sentence of Lemma 11; the description of the measure in non-integer
  dimension; the remark on analyticity in section 6, now marked as
  heuristic; and the sign of the measure normalisation in GATE_6_BOUNDS.
- *Proposition 7.* It is written out in full, for every $`k\ge0`$, in
  GATE_6_PHASE section 9.8 and in Appendix A, with tests at 130 digits on
  twelve contours and $`k`$ up to 3. Corrected: the fourth condition of
  (S), which the certificate had with $`a_1P`$ once where the proof needs
  it twice (harmless numerically; every cover was rerun with the corrected
  line); the statement (F), which was not precise; conditions used but not
  listed in Lemmas 7 and 9; and the scope of section 10, whose integrals
  converge for $`D=4+2\eta`$, $`0<\eta<\tfrac12`$, and not for integer
  $`k\ge1`$. Both have been reviewed: section 9.8 by one pass and Appendix A, line
  by line, by another, each with its own high-precision field; correct
  in substance for every $`k\ge0`$, with corrections of wording and one
  further correction outside the appendix (the paragraph "Equality with
  the Feynman integral" of section 6, which gave a one-line argument that
  is not a proof).

**Settled since earlier versions of this section.**

- *The phase bound with a timelike diagonal.* $`|\arg z|\le2\pi`$ is
  proved at real points (Lemma P), and $`3\pi-0.3`$ on the contour
  (Lemma Q), which is all the argument uses. A bound close to $`2\pi`$ is
  proved in [GATE_6_PHASE.md](GATE_6_PHASE.md), zone by zone: exactly
  $`2\pi`$ for $`r\ge2R`$; $`2\pi+0.05`$ to $`2\pi+0.1`$ for $`r\le R`$; and
  $`2\pi+0.12`$ to $`2\pi+0.19`$ in the blend zone, which sets the overall
  bound, at most $`2\pi+0.1908`$ at every square, under further explicit
  inequalities between the constants that are verified in interval
  arithmetic (`geocusp.phase_bound`, `geocusp.phase_bound_iv`,
  `geocusp.scaled_limit`). It holds for the contour in $`D`$ dimensions.
  The exact value $`2\pi`$ for $`r<2R`$ is not a property of the
  construction: it is false for some contours that satisfy every
  condition. With the default constants and $`\delta_0,\kappa,\nu`$
  multiplied by 0.4 the certificate and all conditions of GATE_6_PHASE
  hold, and at a real point of the inner zone
  $`\arg z=2\pi+3.5\times10^{-7}`$, about $`6\nu`$ (found by a review,
  reproduced with this repository's field). The excess is of order
  $`\nu\sqrt{|u||D'|/(D\delta_0)}`$, from two frames each acting on an
  invariant the other controls. For the default constants as they are
  the largest phase found is $`2\pi-0.33\nu`$, and for the tuned family
  it stayed below $`2\pi`$ at the squares tried; that is numerical. So
  the surveys of section 5, which found $`|\arg z|\le2\pi`$ on the
  contours evaluated, stand as observations about those contours. Two
  earlier statements here were wrong and are withdrawn: the route
  proposed before Lemma Q, a bound
  $`|\operatorname{Im}x_{0c}^2|\le c\,|\operatorname{Re}x_{0c}^2|`$
  beyond a cusp, is false (the ratio reaches $`10^{22}`$, harmlessly,
  because the neighbour's invariant turns by the same angle; what holds
  is a comparison of arguments, which is linear in the field); and the
  excursion bounds in the tables were out of date and now show the values
  the certificate returns, 0.108 and 0.074. The conditions that involve
  $`e`$, namely (D) itself ($`e<0.2`$) and (Q1), are evaluated by the
  certificate from the value it computes and not from the tables.
- *The certificate.* It is verified in interval arithmetic for every
  light-like square: by uniform covers over the ranges of section 9, and
  from there to the degenerate squares with constants scaled with the
  square (GATE_6_PHASE section 7.1). What interval arithmetic certifies
  is the list of inequalities; that they imply the properties of the
  contour is the content of the proofs.
- *The $`D`$-dimensional contour.* Proposition 7 was a proof by
  inspection; it is now proved (see the reviews above). The contour
  serves $`4<D<5`$, which is the range used: Theorems 13.3 and 13.4 of
  CUSP_LOCAL_MODEL and steps A to D of GATE_6_BOUNDS take
  $`0<\eta<\tfrac12`$.

**Limits that remain.**

- *Floating point.* The field itself is evaluated in floating point in
  the surveys. Within about $`10^{-9}`$ of an edge the float64 field loses
  the sign of $`\operatorname{Im}x_{0i}^2`$ at the $`10^{-24}`$ level, and
  within $`10^{-15}`$ of a null line through two adjacent cusps it cannot
  resolve the phases. This is rounding, not a property of the contour:
  `certificate_iv.edge_sign_check` re-evaluates the inner field in
  100-digit arithmetic with exactly null edges at points $`10^{-6}`$ to
  $`10^{-30}`$ from the edges, and every near-cone imaginary part is
  negative, in all three regions. Near the degenerate squares the float64
  field is not an accurate realisation of the contour at all; the
  statements there concern the mathematical contour. For these regions
  the repository has the same field in arbitrary precision, in four
  dimensions and with extra coordinates (`geocusp.contour_mp`, with edges
  null to the working precision). It agrees with the float64 field to
  $`3\times10^{-14}`$ on the test sample and to better than $`10^{-12}`$
  on larger ones. Next to a cusp with a timelike diagonal, at offsets down
  to $`10^{-25}`$ from the null lines and in every transverse direction,
  the largest $`K_c`$ is $`2\nu`$ to eleven digits, which is the bound of
  GATE_6_PHASE Proposition R5′ up to its $`\kappa^2`$ term; float64
  returns values that are wrong by order one at about a quarter of those
  points. And for the scaled family of GATE_6_PHASE section 7.1 at
  distance $`10^{-9}`$ from a degenerate square ($`|D'|=10^{-18}`$,
  $`\delta_0=5\times10^{-20}`$, $`\kappa=\nu=4\times10^{-44}`$), every
  near-cone imaginary part sampled is negative, in all three regions and
  with extra coordinates. The phase stays below $`2\pi`$, by $`2\nu`$, in
  the regions with a timelike diagonal; in the region $`(-,-)`$ it
  exceeds $`2\pi`$, by at most $`10^{-24}`$ in the samples, far inside
  the proved $`2\pi+4e`$ (`tests/test_contour_mp.py`). These are samples,
  not covers.

  A separate review compared the module with the float64 code line by
  line and with an implementation of its own (agreement to $`10^{-47}`$
  on 7,200 points, with up to three extra coordinates), and found that
  eight deliberate alterations of the field are all detected by the
  comparison test. It repeated the check at $`d=10^{-9}`$ with 53,000
  points in each case, aimed at the cutoff shells, at the null lines on
  and beyond the segments, and at the set where the phase at the real
  point is $`2\pi`$, in all three regions and at both ends of
  $`(-,-)`$; and again at 120 digits and at $`d=10^{-12}`$ in the region
  $`(+,-)`$. No near-cone imaginary part was positive and no phase was
  above a proved bound. It found two defects in the module outside the
  tested paths (a rescaled contour was silently replaced by the unit
  one; the far-field weights were undefined at the centre) and two weak
  tests (a single transverse direction, which leaves out the term behind
  the counterexample of GATE_6_PHASE section 6, and a tolerance looser
  than the stated one). All four are repaired. It did not check the
  proofs, and none of this is exhaustive.
- *The contour is not uniform as the square degenerates.* Its constants
  vanish with the small diagonal, and with them the quantitative bounds
  of Lemmas 6, 7 and 9; every statement about the contour is for a fixed
  square. The result it is used for is uniform all the same: the
  regulated integral equals the Mellin–Barnes form at every square,
  whatever contour is used there, and that form is bounded directly
  (GATE_6_BOUNDS, Theorem U:
  $`|\epsilon^2st\,I_\eta[F]-4M[F]|\le C_F\,\eta\,(1+|\log|s/t||)`$ for
  every square).
- *A direct numerical integral over the contour exists for spacelike
  diagonals only* (section 12 D): it agrees with the proved value to
  $`10^{-3}`$, within its statistical error, in five runs (the weight 1
  at two squares; two powers and $`\bar F^{(1)}`$ at one). It tests that
  the contour passes every zero on the Feynman side and the value of the
  integral. The displacement and its Jacobian are tested by a paired
  comparison in the same section, which was added after the review of
  that section and has not itself been reviewed. With a timelike diagonal no
  integral over the contour has been computed; what was integrated
  numerically there is formula $`(*)`$ at $`\varphi>0`$, the
  Feynman-parameter form and the Mellin–Barnes form, and the steps between
  them and the contour (Lemmas 10 to 12 and 15) are proofs.
- *Review* by someone who works with these integrals. All the reviews
  above are automated.

What the argument takes from general analysis: Fubini's theorem and
dominated convergence, Cauchy's theorem in one variable, the ordinary
Stokes theorem for a continuously differentiable map, Fourier inversion,
the Beta and Dirichlet integrals, the Weierstrass product for the Gamma
function, and the identity theorem for analytic functions.

## 14. Reproduce

```bash
PYTHONPATH=src pytest -q tests/test_gate6_contour.py tests/test_schwinger.py
PYTHONPATH=src python -m examples.feynman_contour_survey
PYTHONPATH=src python -m geocusp.solver contour --points 5000
```

## Appendix A. Proposition 7 written out

Proposition 7 of section 11 asserts, by inspection of the derivations of
section 9, that every condition of that section holds for the contour in
$`\mathbb R^{1,3+k}`$ with the constants of $`k=0`$. This appendix replaces
the inspection by proofs. [GATE_6_PHASE.md](GATE_6_PHASE.md) section 9.8
already proves Lemma 5, (H1), (A), (C0) to (C3), (D) and Proposition 6(3)
for every $`k`$; they are not repeated. Here: the continuous
differentiability of $`V`$ and (E); (G) with Lemma 6; (F); (S) with
Lemma 7; (I) with Lemma 9; Lemma Q with (Q1), (Q3); (Q4) with Lemma 10;
and section 10 line by line, for integer $`k`$ and for the picture used
for $`D=4+2\eta`$.

*Dictionary.* The extra coordinates, written $`e`$ in section 11, are
$`\zeta\in\mathbb R^k`$ here, and $`m^2:=\zeta\!\cdot\zeta`$ is the $`\mu=e\!\cdot e`$
of section 11; $`\hat\rho=\rho+m^2`$. (GATE_6_CONTOUR uses $`e`$ also for the
excursion bound and $`\mu`$ also for a constant of Lemma Q; both keep those
meanings here.) The radial factor is $`\sigma`$, as in section 12.C; the
real part of a power $`p`$ is written $`\operatorname{Re}p`$; the exponent of
a weight is $`q`$, not $`k`$.

**Result.** Every item holds in $`\mathbb R^{1,3+k}`$ for every $`k\ge0`$
with the constants that `feynman_contour.certificate` computes, each
literally the four-dimensional number, after the following corrections to
the four-dimensional text or code (details and replacement text in the
accompanying list of flags):

1. (S), fourth condition: the inequality that puts the strips in the inner
   zone must read $`\Delta+2a_1P+B\sqrt{\rho_1}\le R`$; the text and the
   certificate have $`a_1P`$ once. The corrected inequality holds at every
   contour evaluated, and for the family of squares of section 9 it follows
   from (S0) and (C2) (A.5).
2. (F) and item 4 of Proposition 6 are not precise statements; A.4 gives
   one, with $`c=\tfrac12`$, and its proof uses Lemma 6.
3. Lemma 9 uses $`\kappa'\le\tfrac14`$, which (I) does not list; it
   follows from (D). Lemma 7 uses "because $`\nu`$ is small"; the
   inequality needed follows from (E), (G) and (S).
4. Section 10 is a statement about the integral in non-integer dimension
   $`D=4+2\eta`$, $`0<\eta<\tfrac12`$, in the variables $`(x_0,m)`$. For
   integer $`k\ge1`$ its pointwise bounds hold but the integral over
   $`r\ge2R`$ is not absolutely convergent (A.9). So "sections 4, 9 and 10
   hold verbatim" in section 11 is true of the bounds, not of the integral.

Nothing else fails. The remaining flags are wording.

**Status.** Derived by an automated pass and tested numerically as
described in A.11. A separate automated review then went through A.1 to
A.9 line by line, with its own 50-digit field: correct in substance for
every $`k\ge0`$, no wrong step and no constant in the unsafe direction. It
confirmed the corrected (S3′) (the old expression is exceeded at every
contour it sampled, the corrected one holds), the divergence for integer
$`k\ge1`$ and the convergence for $`\eta<\tfrac12`$ at infinity, and
Lemma A.8, and asked for the corrections of wording now made (the
normalisation behind $`B^2\le8/\min|D|`$; where $`\kappa'\le\tfrac14`$
comes from; three sentences about the covers that disagreed). It did not
check the statements taken from GATE_6_PHASE 9.8 for $`k\ge1`$ again, the
figures of A.11 beyond where its own runs overlap, or any integral over
the whole contour.

### A.1 Setting and constants

Notation of GATE_6_PHASE 9.8. A point is $`\hat x=(x_0,\zeta)`$,
$`N=4+k`$; the cusps $`x_i`$, the edges $`p_j`$, the centre $`c`$ and
$`c_\pm`$ have $`\zeta=0`$. The Minkowski product is
$`(a,\zeta)\!\cdot(b,\zeta')=a\!\cdot b-\zeta\!\cdot\zeta'`$; $`|\cdot|`$ is the
Euclidean norm of $`\mathbb R^N`$, $`|a\!\cdot b|\le|a||b|`$, and
$`\|\cdot\|`$ is the operator norm of a matrix for the Euclidean norm.

```math
\hat x-c=(\tau,\hat\xi),\quad\hat\xi=(\vec\xi,\zeta),\quad r=|\hat x-c|,\qquad n_i=\hat x-x_i=(n^0,\hat n),\quad r_i=n_i^2,\qquad u^\mp=x_i-c_\mp .
```

In the frame of $`x_j`$: $`n_j=\alpha p_{j-1}+\beta p_j+\hat y_\perp`$,
$`\hat y_\perp=(y_\perp,\zeta)`$, $`\hat\rho=-\hat y_\perp^2=\rho+m^2`$,
$`D=D_j=2p_{j-1}\!\cdot p_j`$, and

```math
r_j=\alpha\beta D-\hat\rho,\qquad r_{j-1}=\beta D(1+\alpha)-\hat\rho,\qquad r_{j+1}=\alpha D(\beta-1)-\hat\rho . \tag{A.1}
```

Let $`S`$ be the cubic smoothstep: $`S(t)=0`$ for $`t\le0`$,
$`t^2(3-2t)`$ on $`[0,1]`$, $`1`$ for $`t\ge1`$. It is continuously
differentiable on $`\mathbb R`$ with $`0\le S'\le\tfrac32`$ and $`S'=0`$
outside $`(0,1)`$. The field is

```math
V=(1-g)V_{\rm in}+gV_{\rm out},\qquad V_{\rm in}=\sum_jm_jV_j,\qquad V_{\rm out}=-\kappa'\Theta_+(\hat x-c_-)-\kappa'\Theta_-(\hat x-c_+),
```
```math
m_j=S\Big(\frac{|r_{j+2}|}{\delta_0}-1\Big),\qquad g=S\Big(\frac rR-1\Big),\qquad\Theta_\pm=S\Big(\pm\frac{4\tau}{|\hat\xi|}-1\Big),\qquad
V_j=-\operatorname{sign}(D_j)\,\kappa\,(d_\beta p_{j-1}+d_\alpha p_j)+\nu\hat y_\perp ,
```

with $`d=\nabla\Psi`$ of section 2. On the contour
$`X_i=r_i-V^2+2i\,V\!\cdot n_i`$. This is `field_extended`; $`k=0`$ is
`field`.

Constants, all computed by the certificate from the four-dimensional
square ($`\Delta,P,A_1,A_2,\lambda_0,v,\iota_2,M`$ as in GATE_6_PHASE 9.8):

```math
j_{\rm in}=4\Big[\frac{3(2R+\Delta)^2\lambda_0}{\delta_0}+\lambda_0\Big],\quad
j_{\rm out}=\kappa'\Big[1+7.5\Big(1+\frac{\tau_0+\Delta}R\Big)\Big],\quad
j_{\rm bl}=\frac3{2R}\,v,\qquad J=j_{\rm in}+j_{\rm out}+j_{\rm bl},
```
```math
\theta=\max\Big(\frac{512\kappa P^2}{\min_j|D_j|},8\nu B^2\Big),\qquad
\mu=\max\Big(\frac{64\kappa P^2}{\min_j|D_j|},\nu B^2\Big),\qquad B=\max_jB_j ,
```
```math
b_0=\frac{4\delta_0}{\min|D|},\qquad a_1=\frac{\delta_0}{8\max|D|},\qquad\rho_1=\frac{\delta_0^2}{256\max(1,\max|D|\,|u|/\min|D|)} ,
```
```math
c_u(\omega)=(\tau_0-2\Delta)\Big(\frac1{\sqrt{17}}-\frac\Delta{2R}\Big)-\Delta\sqrt{\frac\omega{2R}},\qquad
K=\kappa'(2R+\tau_0+\Delta),\qquad\mu_W=\kappa'\Big(1+\frac{\tfrac32\delta_0+(\tau_0+\Delta)^2}{2M}\Big),
```
```math
\mu_Q=\max\Big(3\mu+\sqrt{3\mu},\ \mu_W+\frac{\sqrt{3\mu}\,K^2}{2\kappa'M}\Big).
```

$`J`$ is the certificate's `jacobian_bound`. $`B_j`$ is the largest
Euclidean norm of a vector of Minkowski square $`-1`$ transverse to the
frame $`j`$ in four dimensions; $`B_j\ge1`$, and
$`|\hat y_\perp|\le B_j\sqrt{\hat\rho}`$ in $`\mathbb R^{1,3+k}`$
(GATE_6_PHASE 9.2 (b)).

From GATE_6_PHASE 9.8, for every $`k\ge0`$, the following are used below
without proof: (L5) Lemma 5 with $`\hat\rho`$,
$`-2V_j\!\cdot n_i\ge\kappa|D_j|\Psi_j+2\nu\hat\rho_j\ge0`$ for
$`i=j-1,j,j+1`$, with $`V_j=0`$ where the right side vanishes; (N)
$`|V_j|\le\lambda_0|n_j|`$, and $`|V|\le v`$,
$`m_j|2V_j\!\cdot n_i|\le\iota_2`$ for $`r\le2R`$; (H1) no point has
$`\max_i|r_i|\le\epsilon_*`$, and if $`|r_i|\le\delta_0`$ one of the frames
$`i-1,i,i+1`$ has weight 1; (A); (C0); (C1) with its margin $`M`$; (C2);
(C3); Lemma F; (D); Proposition 6(3).

### A.2 Continuous differentiability of $`V`$, and (E)

**Lemma A.1 (the building blocks).**

1. $`d=\nabla\Psi`$ is continuously differentiable on $`\mathbb R^2`$,
   vanishes on $`T`$, and $`|d(P)-d(P')|\le8|P-P'|`$.
2. $`V_j`$ is continuously differentiable on $`\mathbb R^N`$,
   $`\|\partial V_j\|\le\lambda_0`$, and $`V_j(x_i)=0`$ for $`i=j-1,j,j+1`$.
3. $`m_j`$ is continuously differentiable on $`\mathbb R^N`$,
   $`|\nabla m_j|\le3|n_{j+2}|/\delta_0`$, and $`\nabla m_j=0`$ unless
   $`\delta_0<|r_{j+2}|<2\delta_0`$.
4. $`g`$ is continuously differentiable on $`\mathbb R^N`$, $`g=0`$ for
   $`r\le R`$, $`|\nabla g|\le\tfrac3{2R}`$, and $`\nabla g=0`$ unless
   $`R<r<2R`$.
5. $`\Theta_\pm`$ are continuously differentiable on
   $`\mathbb R^N\setminus\{c\}`$, $`|\nabla\Theta_\pm|\le7.5/r`$, and
   $`\nabla\Theta_\pm=0`$ unless $`\tfrac14<\pm\tau/|\hat\xi|<\tfrac12`$.

*Proof.* (1) $`\phi'(t)=0,\ t^2,\ 2t-1`$ and $`\phi''(t)=0,\ 2t,\ 2`$ on
$`t\le0`$, $`[0,1]`$, $`t\ge1`$; both are continuous. So $`\Psi\in C^2`$,
with Hessian $`\sum_k\phi''(\ell_k)\nabla\ell_k\nabla\ell_k^{T}`$, which is
non-negative and at most $`2\sum_k\nabla\ell_k\nabla\ell_k^T`$, of trace 8.
$`\Psi\ge0`$ vanishes on $`T`$, so $`d=0`$ there.

(2) $`\hat x\mapsto(\beta,\alpha)`$ and $`\hat x\mapsto\hat y_\perp`$ are
linear, with $`|\alpha|,|\beta|\le A_1|n_j|`$, $`|\hat y_\perp|\le A_2|n_j|`$
(GATE_6_PHASE 9.2 (c)). So $`V_j`$ is $`C^1`$, and for two points
$`|\Delta d|\le8\sqrt2A_1|\Delta\hat x|`$,
$`|\Delta d_\beta p_{j-1}+\Delta d_\alpha p_j|\le\sqrt2P|\Delta d|`$:
$`|\Delta V_j|\le(16\kappa A_1P+\nu A_2)|\Delta\hat x|=\lambda_0|\Delta\hat x|`$.
At $`x_i`$, $`i=j-1,j,j+1`$: $`P`$ is a vertex of $`T`$ and
$`\hat y_\perp=0`$.

(3) The function $`s\mapsto S(|s|/\delta_0-1)`$ is $`C^1`$ on $`\mathbb R`$:
it vanishes identically for $`|s|\le\delta_0`$, in particular near $`s=0`$
where $`|s|`$ is not differentiable, and its derivative is at most
$`\tfrac3{2\delta_0}`$ in modulus. $`r_{j+2}=n_{j+2}^2`$ is a polynomial
whose Euclidean gradient has norm $`2|n_{j+2}|`$, in every dimension.

(4) $`r`$ is smooth away from $`c`$, with $`|\nabla r|=1`$, and $`g`$
vanishes identically on the ball $`r\le R`$, which contains $`c`$.

(5) On $`\hat\xi\ne0`$ the ratio $`\vartheta:=\tau/|\hat\xi|`$ is smooth, and
$`|\nabla\vartheta|^2=|\hat\xi|^{-2}+\tau^2|\hat\xi|^{-4}=r^2|\hat\xi|^{-4}`$.
Where $`S'(\pm4\vartheta-1)\ne0`$, $`|\tau|<\tfrac12|\hat\xi|`$, so
$`|\hat\xi|^2>\tfrac45r^2`$ and $`|\nabla\vartheta|<\tfrac5{4r}`$; hence
$`|\nabla\Theta_\pm|\le\tfrac32\cdot4\cdot\tfrac5{4r}`$. A point of the time
axis $`\hat\xi=0`$ with $`\tau\ne0`$ has a neighbourhood in which
$`|\tau|>\tfrac12|\hat\xi|`$; there $`\Theta_\pm`$ is constant, 1 or 0. At
$`\hat x=c`$ the ratio has no limit and $`\Theta_\pm`$ is not continuous.
$`\square`$

**Proposition A.2 ($`V`$ is $`C^1`$).** $`V`$ is continuously
differentiable on all of $`\mathbb R^N`$.

*Proof.* $`V_{\rm in}`$ is $`C^1`$ on $`\mathbb R^N`$ by (2), (3).
$`V_{\rm out}`$ is $`C^1`$ on $`\mathbb R^N\setminus\{c\}`$ by (5). On
$`\{r>R/2\}`$, which does not contain $`c`$, $`V=(1-g)V_{\rm in}+gV_{\rm out}`$
is a combination of $`C^1`$ functions; on $`\{r<R\}`$, $`V=V_{\rm in}`$. The
two open sets cover $`\mathbb R^N`$. $`\square`$

Remarks. (i) The only point where a building block is discontinuous is
$`c`$ (for $`\Theta_\pm`$); there $`g`$ vanishes identically. The sentence
of section 2, "the cutoffs are locally constant where their arguments are
not smooth", is true of $`m_j`$ (near $`r_{j+2}=0`$), of $`g`$ (near $`c`$)
and of $`\Theta_\pm`$ on the time axis away from $`c`$, not of
$`\Theta_\pm`$ at $`c`$. (ii) Nothing happens at $`\zeta=0`$ or at the
transverse origin $`\hat y_\perp=0`$ of a frame: in the Cartesian
coordinates of $`\mathbb R^{4+k}`$ every block is a $`C^1`$ function of
polynomials in $`\hat x`$ and of $`r`$ and $`|\hat\xi|`$, which are smooth
away from $`c`$ and from the time axis. Polar coordinates in $`\zeta`$ or
in the transverse space are used only to write integrals. (iii) $`V`$ is
not twice differentiable: $`\phi'''`$ and $`S''`$ jump, across
$`\ell_k(P_j)\in\{0,1\}`$, $`|r_i|\in\{\delta_0,2\delta_0\}`$,
$`r\in\{R,2R\}`$, $`|\tau|/|\hat\xi|\in\{\tfrac14,\tfrac12\}`$. The first
derivatives are locally Lipschitz.

**Proposition A.3 ((E)).** For every $`\hat x\in\mathbb R^N`$,

```math
\|\partial V\|\ \le\ (1-g)\,j_{\rm in}+g\,j_{\rm out}+j_{\rm bl}\,\mathbf 1_{R<r<2R}\ \le\ J .
```

*Proof.* $`\partial V=(1-g)\partial V_{\rm in}+g\,\partial V_{\rm out}+(V_{\rm out}-V_{\rm in})\otimes\nabla g`$.
For $`r\le2R`$, by Lemma A.1 (2), (3) and (N),

```math
\|\partial V_{\rm in}\|\le\sum_j\big(m_j\|\partial V_j\|+|V_j||\nabla m_j|\big)\le4\Big[\lambda_0+\lambda_0(2R+\Delta)\frac{3(2R+\Delta)}{\delta_0}\Big]=j_{\rm in}.
```

For $`r\ge R`$: at most one of $`\Theta_\pm`$ and at most one of
$`\nabla\Theta_\pm`$ is non-zero at a point, and
$`|\hat x-c_\mp|\le r+\tau_0`$, so
$`\|\partial V_{\rm out}\|\le\kappa'\big(1+7.5\,\tfrac{r+\tau_0}r\big)\le j_{\rm out}`$.
For $`R<r<2R`$: $`|V_{\rm out}|\le\kappa'(2R+\tau_0)`$,
$`|V_{\rm in}|\le4\lambda_0(2R+\Delta)`$ and $`|\nabla g|\le\tfrac3{2R}`$, so
the last term is at most $`j_{\rm bl}`$. The first term is absent for
$`r\ge2R`$, the second for $`r\le R`$, the third outside $`R<r<2R`$.
$`\square`$

**Corollary A.4.** Assume (E), $`J<1`$.

1. (Lemma 10(b).) $`V(x_i)=0`$ and $`|V(\hat x)|\le J|\hat x-x_i|`$ for
   every $`i`$.
2. (Item 5 of Proposition 6.) $`\hat x\mapsto\hat x+iV(\hat x)`$ is a $`C^1`$
   embedding of $`\mathbb R^N`$ in $`\mathbb C^N`$, and
   $`(1-J)^N\le|\det(1+i\,\partial V)|\le(1+J)^N`$.
3. The extra component is $`V_\zeta=\sigma\zeta`$ with
   $`\sigma=(1-g)\nu\sum_jm_j-g\kappa'(\Theta_++\Theta_-)`$, and
   $`|\sigma|\le\min\big(J,\max(4\nu,\kappa')\big)`$.

*Proof.* (1) $`|x_i-c|\le\Delta<R`$, so $`V=V_{\rm in}`$ at $`x_i`$; the frames
$`i-1,i,i+1`$ vanish there by Lemma A.1 (2), and the frame $`i+2`$ has
weight $`S(|r_i|/\delta_0-1)=0`$. $`V`$ is $`C^1`$ on the segment from
$`x_i`$ to $`\hat x`$ with $`\|\partial V\|\le J`$. (2) The map is a graph
over its real part. The eigenvalues $`\mu_k`$ of the real matrix
$`\partial V`$ have $`|\mu_k|\le J`$, and
$`\det(1+i\partial V)=\prod_k(1+i\mu_k)`$ with
$`1-J\le|1+i\mu_k|\le1+J`$. (3) The formula is read off the definition.
$`0\le(1-g)\nu\sum m_j\le4\nu`$ and $`0\le g\kappa'(\Theta_++\Theta_-)\le\kappa'`$.
$`V_\zeta`$ vanishes at $`\zeta=0`$, so $`|\sigma||\zeta|\le J|\zeta|`$.
$`\square`$

(E) is stated for the Jacobian in all $`4+k`$ variables; the block of the
extra coordinates is included. No constant changes with $`k`$.

### A.3 (G): Lemma 6

**Lemma 6 in $`\mathbb R^{1,3+k}`$.** Let $`r\le R`$, $`|r_i|\le\delta_0`$
and $`\theta\le1`$. Then $`\operatorname{Im}X_i\le0`$,

```math
|V^2|\le|V|^2\le\frac\theta2\,|\operatorname{Im}X_i|,\qquad|X_i|\ge\tfrac12\max\big(|r_i|,|\operatorname{Im}X_i|\big),
```

and $`|\operatorname{Im}X_i|\ge2\nu\hat\rho_j`$ for every frame $`j\ne i+2`$
with $`m_j=1`$.

*Proof.* $`V=V_{\rm in}`$ and $`m_{i+2}=0`$. With
$`b_j:=\tfrac{\kappa|D_j|}2\Psi_j+\nu\hat\rho_j`$, (L5) gives
$`-\operatorname{Im}X_i=-2V\!\cdot n_i\ge2\sum_{j\ne i+2}m_jb_j\ge0`$; this is
the last claim. By $`|d_\beta p_{j-1}+d_\alpha p_j|\le\sqrt2P|d_j|`$,
$`|\hat y_\perp|\le B\sqrt{\hat\rho_j}`$ and $`|d_j|^2\le16\Psi_j`$ (Lemma 5),

```math
|V_j|^2\le4\kappa^2P^2|d_j|^2+2\nu^2B^2\hat\rho_j\le64\kappa^2P^2\Psi_j+2\nu^2B^2\hat\rho_j .
```

At most three frames are on and $`m_j^2\le m_j`$, so
$`|V|^2\le3\sum m_j|V_j|^2\le4\sum m_j|V_j|^2\le\theta\sum m_jb_j\le\tfrac\theta2|\operatorname{Im}X_i|`$.
If $`|\operatorname{Im}X_i|\ge|r_i|`$ then
$`|X_i|\ge|\operatorname{Im}X_i|`$. Otherwise
$`|X_i|\ge|r_i|-|V^2|\ge(1-\tfrac\theta2)|r_i|\ge\tfrac12|r_i|`$.
$`\square`$

This is the proof of section 10 with $`\hat\rho`$ for $`\rho`$; it uses the
dimension only through $`|\hat y_\perp|\le B\sqrt{\hat\rho}`$. GATE_6_PHASE
9.2 (c) states this and does not write the proof out. $`\theta`$ is the
four-dimensional number. (G) is the condition $`\theta\le1`$; in the code
it is the key `F_theta_small`.

### A.4 (F): item 4 of Proposition 6

Section 9 (F) and item 4 of Proposition 6 say "near a cusp" and
"$`c=\tfrac12`$ up to the negligible $`|V|^2`$". The statement that holds:

**Proposition A.5 (item 4).** Assume (G) and (H1). Let $`r\le R`$ and let
the frame $`j`$ have weight $`m_j=1`$. For $`i\in\{j-1,j,j+1\}`$ write
$`r_i=q_i-\hat\rho`$ as in (A.1), that is $`q_j=\alpha\beta D`$,
$`q_{j-1}=\beta D(1+\alpha)`$, $`q_{j+1}=\alpha D(\beta-1)`$. If
$`|r_i|\le\delta_0`$ then

```math
|X_i|\ \ge\ \tfrac12\max\big(|q_i-\hat\rho|,\ 2\nu\hat\rho\big)\ \ge\ \frac\nu2\max\big(\hat\rho,\ |q_i|\big).
```

In particular all three bounds hold on
$`N_j:=\{r\le R,\ |r_{j-1}|,|r_j|,|r_{j+1}|\le\delta_0\}`$, which is a
neighbourhood of $`x_j`$; there $`V=V_j`$ exactly,
$`|\alpha D|,|\beta D|\le2\delta_0`$ and
$`\hat\rho\le\delta_0+4\delta_0^2/|D|`$.

*Proof.* Lemma 6 gives the first inequality. For the second put
$`a=|q_i|`$. If $`\hat\rho\ge a/2`$ then
$`2\nu\hat\rho\ge\nu\max(\hat\rho,a)`$. If $`\hat\rho<a/2`$ then
$`|q_i-\hat\rho|>a/2=\tfrac12\max(\hat\rho,a)\ge\nu\max(\hat\rho,a)`$,
because $`\nu\le\tfrac18`$ by $`\theta\le1`$ and $`B\ge1`$. On $`N_j`$:
(A.1) gives $`\beta D=r_{j-1}-r_j`$, $`\alpha D=r_j-r_{j+1}`$ and
$`\hat\rho=\alpha\beta D-r_j`$; the frames $`j-1,j+1,j+2`$ have weights
$`S(|r_{j+1}|/\delta_0-1)`$, $`S(|r_{j-1}|/\delta_0-1)`$,
$`S(|r_j|/\delta_0-1)`$, all zero; and $`|r_{j+2}|>\epsilon_*>2\delta_0`$
by (H1), so $`m_j=1`$. $`\square`$

The bound is sharp up to the factor 4: on the cone $`r_i=0`$ with
$`\hat\rho=q_i`$ and $`V=V_j`$, $`|X_i|\approx2\nu\hat\rho`$. Outside the
set $`|r_i|\le\delta_0`$ the statement is not needed and not claimed. The
transverse variable is $`\hat\rho`$; no constant depends on $`k`$.

### A.5 (S): the strips, and Lemma 7

In the frame of $`x_j`$,

```math
S_j^+=\{-a_1\le\beta\le1-b_0,\ |\alpha|\le a_1,\ \hat\rho\le\rho_1\},\qquad
S_j^-=\{-a_1\le-\alpha\le1-b_0,\ |\beta|\le a_1,\ \hat\rho\le\rho_1\}.
```

$`S_j^+`$ surrounds the edge from $`x_j`$ to $`x_{j+1}=x_j+p_j`$, $`S_j^-`$
the edge from $`x_j`$ to $`x_{j-1}=x_j-p_{j-1}`$. Conditions (S), with
$`D_\vee=\max_j|D_j|`$, $`D_\wedge=\min_j|D_j|`$:

```math
\text{(S0)}\ \ b_0<\tfrac12;\qquad\text{(S2)}\ \ a_1D_\vee(1+a_1)+\rho_1\le\delta_0;
```
```math
\text{(S1)}\ \ D_\wedge(b_0-a_1)-a_1D_\vee-\rho_1-2\sqrt{\rho_1D_\vee|u|/D_\wedge}\ \ge2\delta_0;\qquad
\text{(S3}'\text{)}\ \ \Delta+2a_1P+B\sqrt{\rho_1}\le R .
```

(S3′) differs from the fourth condition of section 9 and from the
certificate's `S3_strips_inside`, which have $`a_1P`$ in place of
$`2a_1P`$.

**Lemma A.6 (geometry of the strips).** Assume (S0) to (S2) and (S3′). On
$`S_j^+`$ and on $`S_j^-`$:

1. $`r\le\Delta+2a_1P+B_j\sqrt{\rho_1}\le R`$;
2. $`|r_j|\le\delta_0`$, and $`|r_{j+1}|\le\delta_0`$ on $`S_j^+`$,
   $`|r_{j-1}|\le\delta_0`$ on $`S_j^-`$;
3. $`|r_{j+2}|\ge2\delta_0`$, so $`m_j=1`$;
4. the interiors of the eight strips cover the four closed edge segments.

*Proof.* On $`S_j^+`$. $`a_1<1`$ and $`0<b_0`$, so $`|\beta|\le1`$ and
$`|\beta-1|\le1+a_1`$.

(1) Put $`\beta^*=\max(\beta,0)\in[0,1]`$. The point $`x_j+\beta^*p_j`$ lies
on the edge segment, so it is within $`\Delta`$ of $`c`$. Then
$`\hat x-c=(x_j+\beta^*p_j-c)+(\beta-\beta^*)p_j+\alpha p_{j-1}+\hat y_\perp`$
with $`|\beta-\beta^*|\le a_1`$, $`|\alpha|\le a_1`$,
$`|\hat y_\perp|\le B_j\sqrt{\hat\rho}`$. Both the term in $`p_j`$ and the
term in $`p_{j-1}`$ can be present, which is why $`a_1P`$ enters twice.

(2) By (A.1), $`|r_j|\le a_1|D|+\rho_1`$ and
$`|r_{j+1}|\le a_1|D|(1+a_1)+\rho_1`$; use (S2).

(3) With $`D'=D_{j+1}`$ and $`q'`$ the transverse part of $`p_{j+1}`$
(GATE_6_PHASE 9.8, (H1)),
$`r_{j+2}=r_j+D'(1+\alpha-\beta)-2\hat y_\perp\!\cdot q'`$,
$`|\hat y_\perp\!\cdot q'|\le\sqrt{\hat\rho\,uD'/D}`$, and
$`1+\alpha-\beta\ge b_0-a_1>0`$. So
$`|r_{j+2}|\ge|D'|(b_0-a_1)-a_1|D|-\rho_1-2\sqrt{\rho_1|u||D'|/|D|}`$, which is
at least the left side of (S1).

(4) The interior of $`S_j^+`$ contains the points of the edge with
$`-a_1<\beta<1-b_0`$. In the frame of $`x_{j+1}`$ the same edge is
$`\alpha'=\beta-1`$, $`\beta'=0`$, and the interior of $`S_{j+1}^-`$
contains its points with $`b_0<\beta<1+a_1`$. Since $`b_0<1-b_0`$ the two
open intervals cover $`[0,1]`$.

On $`S_j^-`$ exchange $`\alpha\leftrightarrow-\beta`$ and
$`j+1\leftrightarrow j-1`$; in (3), $`1+\alpha-\beta\ge b_0-a_1`$ again.
$`\square`$

**Lemma 7 in $`\mathbb R^{1,3+k}`$.** Assume (S0) to (S2), (S3′), (G),
(E) and $`v^2<\delta_0/2`$. On $`S_j^+`$ the frame $`j`$ has weight 1, the
frames $`j-1`$ and $`j+2`$ have weight 0, and

```math
|X_j|\ge\nu\hat\rho,\qquad
|X_{j+1}|\ge\frac\nu4\max\Big(\hat\rho,\frac{|\alpha D|b_0}2\Big),\qquad
|X_{j-1}|\ge\frac\nu4\max\Big(\hat\rho,\frac{|\beta D|}2\Big),\qquad
|X_{j+2}|\ge\delta_0 .
```

On $`S_j^-`$ the same holds with $`j+1`$ and $`j-1`$ exchanged and
$`\alpha`$ and $`\beta`$ exchanged in the two middle bounds.

*Proof.* On $`S_j^+`$. Weights: Lemma A.6 (2), (3). By Lemma A.6 (1),
$`r\le R`$, so Lemma 6 applies to $`i=j`$ and $`i=j+1`$, with
$`|\operatorname{Im}X_i|\ge2\nu\hat\rho`$: $`|X_i|\ge\tfrac12\max(|r_i|,2\nu\hat\rho)`$.
This is the first bound. Second: $`r_{j+1}=\alpha D(\beta-1)-\hat\rho`$ and
$`1-\beta\ge b_0`$. If $`\hat\rho\le\tfrac12|\alpha D|(1-\beta)`$ then
$`|r_{j+1}|\ge\tfrac12|\alpha D|b_0`$; otherwise
$`2\nu\hat\rho>\nu|\alpha D|b_0`$. Third: if $`|r_{j-1}|\le\delta_0`$ the
frame $`j+1`$ is off, Lemma 6 applies to $`i=j-1`$, and with
$`r_{j-1}=\beta D(1+\alpha)-\hat\rho`$, $`1+\alpha\ge1-a_1\ge\tfrac12`$ the
same two cases give the bound. If $`|r_{j-1}|>\delta_0`$ then
$`|X_{j-1}|\ge\delta_0-v^2\ge\delta_0/2`$, and the right side is at most
$`\tfrac\nu4\max(\rho_1,D_\vee/2)`$ because $`|\beta|\le1`$. Now
$`\rho_1\le\delta_0`$ by (S2) and $`\nu\le\tfrac18`$ by (G); and
$`\nu D_\vee\le2\nu P^2\le2\lambda_0(2R+\Delta)^2=\iota_2<\delta_0/6`$, the
last by (E) ($`j_{\rm in}<1`$). So the right side is below $`\delta_0/2`$.
Fourth: $`|r_{j+2}|\ge2\delta_0`$ and $`v^2<\delta_0/2`$. $`\square`$

The sentence "which exceeds the right side because $`\nu`$ is small" in the
proof of section 10 is the step just written; it uses (E), (G) and (S2).

*The corrected (S3′) in the family of section 9.* For the squares of the
certificate (edges in a three-dimensional subspace, each with time
component $`\pm1`$, so $`|p_j|^2=2`$) the interval code bounds $`B_j^2`$ by
$`1+|v|^2/(a\!\cdot b)^2=4|p_{j-1}||p_j|/|D_j|`$, which equals $`8/|D_j|`$
in that normalisation (the exact value is $`B_j^2=4|p_{j-1}||p_j|/|D_j|-1`$;
for a rescaled square the derivation below does not apply and the
certificate evaluates the inequality). With
(S0), $`8\delta_0<D_\wedge`$: $`a_1<\tfrac1{64}`$, so $`2a_1P\le\Delta/16`$
($`P\le2\Delta`$); $`\sqrt{\rho_1}\le\delta_0/16`$, so
$`B\sqrt{\rho_1}\le\sqrt{8/D_\wedge}\,\delta_0/16<\sqrt{\delta_0}/16`$. Hence
$`\Delta+2a_1P+B\sqrt{\rho_1}<2\Delta+\sqrt{\delta_0}\le R/\sqrt5`$ by (C2).
So (S3′) is implied by (S0) and (C2) there. The interval covers were
nevertheless rerun with the corrected line in the three modules: every
box passes, in all three regions.

### A.6 (I): Lemma 9

Conditions (I): a number $`\omega>0`$ with $`c_u:=c_u(\omega)\ge2\omega`$ (the
certificate takes the fixed point $`\omega=c_u/2`$; the interval version
any such $`\omega`$), and

```math
\text{(I1)}\ \ \kappa'^2\big[2(2R+\Delta)(\tau_0+\Delta)+(\tau_0+\Delta)^2\big]\le\frac{\omega R}2,\quad2\kappa'^2(\tau_0+\Delta)\le\frac\omega4;\qquad
\text{(I2)}\ \ 2\big(2\Delta+\sqrt{2\omega R}\big)\le\frac{4R}{\sqrt5},\quad2R>\frac{5\omega}4 .
```

**Lemma 9 in $`\mathbb R^{1,3+k}`$.** Assume (C0), $`R/\sqrt{17}>\Delta`$,
(I) and $`\kappa'\le\tfrac14`$. Then for $`r\ge2R`$ and every $`i`$,

```math
|X_i|\ \ge\ 2\kappa'\max\big(|r_i|,\ \omega r\big)\ \ge\ c_\infty\,\kappa'\max\big(r,|y^2|\big),\qquad c_\infty=\frac{2\min(1,\omega)}{1+3\Delta},\quad y=\hat x-c .
```

More precisely: if $`|r_i|\ge\omega r`$ then
$`|\operatorname{Re}X_i|\ge\tfrac12|r_i|`$; if $`|r_i|<\omega r`$ then
$`|\tau|\ge\tfrac12|\hat\xi|`$ and
$`|\operatorname{Im}X_i|\ge2\kappa'(c_u-\omega)r\ge2\kappa'\omega r`$.

*Proof.* Here $`V=V_{\rm out}=-\kappa'\vartheta(n+u)`$ with
$`\vartheta\in[0,1]`$ the one of $`\Theta_\pm`$ that can be non-zero and
$`u=u^\mp`$; so $`V^2=\kappa'^2\vartheta^2(n^2+2n\!\cdot u+u^2)`$ and
$`\operatorname{Im}X_i=-2\kappa'\vartheta(n^2+n\!\cdot u)`$, with $`n=n_i`$.

*Case $`|n^2|\ge\omega r`$.* $`|n|\le r+\Delta`$, $`|u|\le\tau_0+\Delta`$, so
$`\kappa'^2(2|n||u|+|u|^2)\le\kappa'^2[2(r+\Delta)(\tau_0+\Delta)+(\tau_0+\Delta)^2]`$.
The right side is affine in $`r`$; by (I1) it is at most $`\omega r/4`$ at
$`r=2R`$ and its slope is at most $`\omega/4`$, so it is at most
$`\omega r/4\le|n^2|/4`$ for $`r\ge2R`$. Hence
$`|\operatorname{Re}X_i|\ge|n^2|(1-\kappa'^2)-\tfrac14|n^2|\ge\tfrac12|n^2|`$,
using $`\kappa'^2\le\tfrac14`$.

*Case $`|n^2|<\omega r`$.* As in (C2) with $`\omega r`$ for $`\delta_0`$:
$`|n^0|\ge|\hat n|-\sqrt{\omega r}`$, so
$`|\tau|\ge|\hat\xi|-\tfrac12\xi_r`$, $`\xi_r:=2(2\Delta+\sqrt{\omega r})`$. If
$`|\hat\xi|\ge\xi_r`$ then $`|\tau|\ge\tfrac12|\hat\xi|`$. If
$`|\hat\xi|<\xi_r`$ then $`|\tau|>\sqrt{r^2-\xi_r^2}\ge\tfrac12\xi_r`$
provided $`\xi_r\le\tfrac2{\sqrt5}r`$; the function
$`\tfrac2{\sqrt5}r-\xi_r`$ is non-negative at $`r=2R`$ and increasing for
$`r>\tfrac54\omega`$, both by (I2). So $`|\tau|\ge\tfrac12|\hat\xi|`$ and
$`\vartheta=1`$. Take $`\tau>0`$ (the other sign is the mirror image). As in
(C1): $`n^0\ge r/\sqrt5-\Delta\ge r/\sqrt{17}-\Delta>0`$,
$`|\hat n|\le n^0+\sqrt{\omega r}`$, and, $`u`$ having no
$`\zeta`$-component,
$`n\!\cdot u\ge(\tau_0-\Delta)n^0-\Delta|\hat n|\ge(\tau_0-2\Delta)(r/\sqrt{17}-\Delta)-\Delta\sqrt{\omega r}\ge c_ur`$
for $`r\ge2R`$. So $`n^2+n\!\cdot u\ge(c_u-\omega)r`$.

In the first case $`|X_i|\ge\tfrac12|n^2|\ge2\kappa'\max(|n^2|,\omega r)`$,
because $`\kappa'\le\tfrac14`$; in
the second $`|X_i|\ge2\kappa'\omega r>2\kappa'|n^2|`$. Finally
$`n=y-(x_i-c)`$ gives $`|n^2-y^2|\le2r\Delta+\Delta^2\le3\Delta r`$, so
$`\max(r,|y^2|)\le(1+3\Delta)\max(r,|n^2|)`$. $`\square`$

With $`\varsigma:=|\tau|-|\hat\xi|`$,
$`|y^2|=|\varsigma|(|\tau|+|\hat\xi|)\ge|\varsigma|r`$, so
$`|X_i|\ge c_\infty\kappa'\,r\max(1,|\varsigma|)`$.

The text of section 10 says "for small $`\kappa'`$" where
$`\kappa'^2\le\tfrac14`$ is used (and $`\kappa'\le\tfrac14`$ to combine the
two cases into one constant), and (I) does not list it. It follows from
(I) itself ($`c_u<(\tau_0-2\Delta)/\sqrt{17}`$ and
$`2\kappa'^2(\tau_0+\Delta)\le\omega/4\le c_u/8`$ give
$`\kappa'^2<1/(16\sqrt{17})`$), and also from the certificate's test
$`e<0.2`$, which gives $`4\kappa'\le\tan0.2`$, $`\kappa'<0.051`$. The constants $`c_u,\omega`$ are
the four-dimensional numbers; $`\hat\xi`$ and $`\hat n`$ include $`\zeta`$.

### A.7 Lemma Q, with (Q1) and (Q3)

(Q1): $`\gamma:=c_0+3e<\tfrac\pi2`$ and $`\mu_Q\tan\gamma<1`$, $`c_0=0.3`$.
(Q3): $`(2R/\sqrt{17}-\Delta)(\tau_0-2\Delta)>2\kappa'^2\Delta^2/(1-\kappa'^2)`$.

**Lemma A.7 (the claim of Lemma Q).** Assume (C0), (C1), (C2), (D)
($`v^2<\delta_0/2`$) and (Q3).

1. If $`r\le R`$ and $`|r_i|\le\delta_0`$:
   $`|V^2|\le|V|^2\le3\mu\,|\operatorname{Im}X_i|`$.
2. If $`R<r<2R`$ and $`|r_i|\le\delta_0/2`$:
   $`|V^2|\le\mu_Q\,|\operatorname{Im}X_i|`$.
3. If $`r\ge2R`$: there is no $`i`$ with $`V^2<0`$ and $`|r_i|\le|V^2|`$.

*Proof.* (1) $`V=V_{\rm in}`$, the frame $`i+2`$ is off. By (L5),
$`I_j:=-2V_j\!\cdot n_i\ge\kappa|D_j|\Psi_j+2\nu\hat\rho_j`$, and as in A.3
$`|V_j|^2\le64\kappa^2P^2\Psi_j+2\nu^2B^2\hat\rho_j\le\mu I_j`$. Three frames
at most: $`|V_{\rm in}|^2\le3\sum m_j|V_j|^2\le3\mu I_{\rm in}`$,
$`I_{\rm in}:=-2V_{\rm in}\!\cdot n_i=\sum m_jI_j=|\operatorname{Im}X_i|`$.

(2) By (C2), $`\vartheta=1`$: $`V=(1-g)V_{\rm in}+gW`$, $`W=-\kappa'(n+u)`$.
By (C1), $`I_W:=-2W\!\cdot n=2\kappa'(n^2+n\!\cdot u)\ge2\kappa'M`$. Since
$`2n\!\cdot u=I_W/\kappa'-2n^2`$ and $`|n^2|\le\delta_0/2`$,
$`|W^2|=\kappa'^2|n^2+2n\!\cdot u+u^2|\le\kappa'^2(\tfrac32\delta_0+(\tau_0+\Delta)^2)+\kappa'I_W\le\mu_WI_W`$.
Also $`|W|\le K`$ and, by (1) for $`V_{\rm in}`$ (its proof does not use
$`r\le R`$), $`2|V_{\rm in}||W|\le2\sqrt{3\mu I_{\rm in}}\,K\le\sqrt{3\mu}(I_{\rm in}+K^2)`$.
Then, with $`K^2\le K^2I_W/(2\kappa'M)`$,

```math
|V^2|\le(1-g)^2\,3\mu I_{\rm in}+g(1-g)\sqrt{3\mu}\,(I_{\rm in}+K^2)+g^2\mu_WI_W\le\mu_Q\big[(1-g)I_{\rm in}+gI_W\big]=\mu_Q|\operatorname{Im}X_i| .
```

(3) $`V=\vartheta W`$. If $`\vartheta=0`$ then $`V^2=0`$. Let
$`\vartheta>0`$, say $`\tau>\tfrac14|\hat\xi|`$; then
$`n^0\ge2R/\sqrt{17}-\Delta>0`$. Suppose $`V^2<0`$ and
$`|n^2|\le|V^2|`$, and put $`q=\sqrt{|n^2|}`$. Then
$`|\hat n|\le n^0+q`$ and
$`n\!\cdot u\ge n^0(\tau_0-2\Delta)-q\Delta`$. $`V^2<0`$ means
$`(n+u)^2=n^2+2n\!\cdot u+u^2<0`$, with $`u^2>0`$. If $`n\!\cdot u\ge0`$ then
$`|(n+u)^2|\le|n^2|`$, so $`|n^2|\le\kappa'^2|n^2|`$, $`n^2=0`$ and
$`(n+u)^2>0`$: impossible. If $`n\!\cdot u<0`$ then
$`n^0(\tau_0-2\Delta)<q\Delta`$ and
$`q^2\le\kappa'^2(q^2+2q\Delta)`$, so
$`q\le2\kappa'^2\Delta/(1-\kappa'^2)`$ and
$`(2R/\sqrt{17}-\Delta)(\tau_0-2\Delta)<2\kappa'^2\Delta^2/(1-\kappa'^2)`$,
against (Q3). $`\square`$

**Lemma Q in $`\mathbb R^{1,3+k}`$.** Let one diagonal be timelike and
assume the hypotheses of Lemma A.7 and (Q1). Then
$`|\arg z|\le3\pi-c_0`$ on the contour.

*Proof.* Take $`s>0`$. By (D) the arguments $`a_i`$ of the $`X_i`$ lie in
$`[-\pi-e,e]`$ and $`\arg z=\pi+a_2+a_4-a_1-a_3\ge-\pi-4e`$. Suppose
$`\arg z>3\pi-c_0`$. Bounding three of the four terms by their extreme
values gives $`a_2>-\gamma`$ and $`a_1,a_3<-\pi+\gamma`$; with $`e<\gamma<\tfrac\pi2`$:
$`\operatorname{Re}X_2>0`$, $`\operatorname{Re}X_1<0`$,
$`\operatorname{Re}X_3<0`$ and
$`|\operatorname{Im}X_2|\le\tan\gamma\,\operatorname{Re}X_2`$. In the frame of
$`x_2`$, with $`A=\beta D`$, $`B=-\alpha D`$, $`D=s>0`$: $`r_2=w`$,
$`r_1=w+A`$, $`r_3=w+B`$, $`w=-AB/D-\hat\rho`$. The three sign conditions
read $`w>V^2`$, $`A<V^2-w<0`$, $`B<V^2-w<0`$. So $`AB>0`$, $`w<0`$,
$`V^2<w<0`$, $`|r_2|<|V^2|`$ and
$`|\operatorname{Im}X_2|\le\tan\gamma\,(w-V^2)\le\tan\gamma\,|V^2|`$. By
Lemma A.7 (3) the point has $`r<2R`$; then $`|r_2|<|V^2|\le v^2<\delta_0/2`$
and Lemma A.7 (1), (2) give $`|V^2|\le\mu_Q|\operatorname{Im}X_2|`$ (note
$`3\mu\le\mu_Q`$). Hence $`|V^2|\le\mu_Q\tan\gamma\,|V^2|<|V^2|`$, a
contradiction. For $`t>0`$ exchange the two pairs of cusps.
$`\square`$

This is the proof of section 5 with $`\hat\rho`$ for $`\rho`$ and
$`\hat n`$ for $`\vec n`$; $`W`$ is the $`(4+k)`$-vector $`-\kappa'(n+u)`$,
whose $`\zeta`$-component is what makes $`W^2=\kappa'^2(n+u)^2`$ and
$`-2W\!\cdot n=2\kappa'(n^2+n\!\cdot u)`$ hold with the $`D`$-dimensional
$`n^2`$. $`\mu,\mu_W,\mu_Q,K`$ are the four-dimensional numbers. (In the
text of section 5 the symbol $`(x_0-c)^2`$ in the last paragraph of the
proof stands for $`(x_0-c_\mp)^2`$.) With a timelike diagonal
GATE_6_PHASE section 9 proves the stronger bound $`2\pi+0.19`$ in
$`D`$ dimensions; Lemma Q is not needed for it.

### A.8 (Q4) and Lemma 10

(Q4): $`\kappa'(\tau_0+\Delta)<(1-\kappa')(R/\sqrt{17}-\Delta)`$ and
$`2(R/\sqrt{17}-\Delta)>8\kappa'^2\Delta/(3(1-\kappa'^2))`$. With
$`Y_i(\varphi,\lambda)=(\hat n+i\lambda\hat V)^2_{\rm E}-e^{-2i\varphi}(n^0+i\lambda V^0)^2`$,
where $`(\cdot)^2_{\rm E}`$ is the bilinear Euclidean square of the space
part (including $`\zeta`$), and $`n=n_i`$:

**Lemma 10 in $`\mathbb R^{1,3+k}`$.**

(a) $`\operatorname{Im}\big(e^{i\varphi}Y_i\big)=\sin\varphi\,(|n|^2-\lambda^2|V|^2)-2\lambda\cos\varphi\,V\!\cdot n`$.

(b) $`|V|\le J|n_i|`$ for every $`i`$.

(c) Assume (C0) to (C2), (D), (E), (Q4), and let
$`0<\varphi\le\varphi_0=\delta_0/\big(8((2R+\Delta)^2+v^2)\big)`$. Then for
$`0\le\lambda\le1`$, $`Y_i(\varphi,\lambda)\ne0`$ at every
$`\hat x\ne x_i`$. (At $`\hat x=x_i`$, $`Y_i=0`$ for every $`\lambda`$.)

(d) As in section 11, with the same $`c_J`$.

*Proof.* (a) is the expansion of section 11; it is an identity between
the components of $`n`$ and $`V`$ in any dimension. (b) is Corollary A.4.
(c) If $`V\!\cdot n\le0`$, (a) and (b) give
$`\operatorname{Im}(e^{i\varphi}Y)\ge\sin\varphi(1-J^2)|n|^2>0`$. Let
$`V\!\cdot n>0`$. For $`r<2R`$ this forces $`|r_i|>\delta_0`$ (by (A), (C1),
(C2), GATE_6_PHASE 9.8); write
$`Y=-X_i^\lambda+(1-e^{-2i\varphi})(n^0+i\lambda V^0)^2`$ with
$`X_i^\lambda=r_i-\lambda^2V^2+2i\lambda V\!\cdot n`$. Then
$`|X_i^\lambda|\ge\delta_0-v^2\ge\delta_0/2`$ and the second term is at most
$`2\varphi(|n|^2+|V|^2)\le\delta_0/4`$. For $`r\ge2R`$:
$`V=-\kappa'\vartheta(n+u)`$ with $`\vartheta>0`$ and
$`n^2+n\!\cdot u<0`$; take $`\tau>0`$, so $`n^0\ge R/\sqrt{17}-\Delta>0`$.
$`\operatorname{Re}Y=-(n^2-\lambda^2V^2)+(1-\cos2\varphi)\big((n^0)^2-\lambda^2(V^0)^2\big)-2\lambda\sin2\varphi\,n^0V^0`$.
$`V^0=-\kappa'\vartheta(n^0+u^0)<0`$ and
$`|V^0|\le\kappa'(n^0+\tau_0+\Delta)<n^0`$ by the first part of (Q4); so the
last two terms are $`\ge0`$. With $`\varepsilon=\lambda\kappa'\vartheta`$,
$`n^2-\lambda^2V^2=(1-\varepsilon^2)n^2-\varepsilon^2(2n\!\cdot u+u^2)`$. If
$`n\!\cdot u\ge0`$ this is negative ($`n^2<0`$, $`u^2>0`$). If $`n\!\cdot u<0`$
then, $`u`$ having no $`\zeta`$-component,
$`(\tau_0-\Delta)n^0<\Delta|\hat n|`$, so $`|\hat n|>2n^0`$,
$`n^2\le-\tfrac34|\hat n|^2`$, $`|n\!\cdot u|\le\Delta|\hat n|`$, and the
expression is at most
$`-\tfrac34(1-\varepsilon^2)|\hat n|^2+2\varepsilon^2\Delta|\hat n|<0`$ by the
second part of (Q4). So $`\operatorname{Re}Y>0`$. (d) The proof of
section 11 uses (a), (b) and Lemma 6 only. $`\square`$

This is the statement and the proof of section 11 as they now stand
(with $`n\ne0`$ and with $`v^2`$ in $`\varphi_0`$); $`\varphi_0<\tfrac\pi2`$
because $`\delta_0<(2R)^2`$ by (C2). Nothing in them depends on $`k`$:
$`\hat n`$ includes $`\zeta`$, $`u`$ does not.

### A.9 The integral: integer $`k`$, non-integer dimension, section 10 line by line

Let $`h`$ be the integrand as a function of the complex point: a function
of the four $`X_i`$, with $`|h|\le\mathcal A\,(1+|L|)^q/\prod_i|X_i|`$,
$`L=\log z`$, for a weight of polynomial growth, or
$`|h|\le e^{\Phi|\operatorname{Im}p|}\prod_i|X_i|^{-a_i}`$ with
$`a_i=1\pm\operatorname{Re}p`$ alternating, for $`z^p`$; $`\Phi`$ bounds
$`|\arg z|`$ on the contour.

**Integer $`k`$.** The integral over the contour is
$`\int_{\mathbb R^{4+k}}h\,\det(1+i\partial V)\,d^4x_0\,d^k\zeta`$, with the
$`(4+k)\times(4+k)`$ Jacobian of A.2.

**Lemma A.8 (the radial reduction).** For $`k\ge2`$, at a point with
$`m=|\zeta|>0`$,

```math
\det\nolimits_{4+k}(1+i\,\partial V)=(1+i\sigma)^{k-1}\,\det\nolimits_5\big(1+i\,\partial V^{(1)}\big),
```

where $`V^{(1)}=(V_4,\sigma m)`$ is the field of $`k=1`$ at $`(x_0,m)`$ and
$`\partial V^{(1)}`$ its Jacobian in $`(x_0,m)`$. The $`X_i`$ at
$`(x_0,\zeta)`$ are those of $`k=1`$ at $`(x_0,m)`$.

*Proof.* $`V_4`$ and $`\sigma`$ depend on $`\zeta`$ through $`m`$ only
(GATE_6_PHASE 9.5), and $`V_\zeta=\sigma\zeta`$. Rotate $`\zeta`$ to
$`(m,0,\dots,0)`$. Then $`\partial V_4/\partial\zeta_a`$ and
$`\partial(\sigma\zeta_b)/\partial x_0`$ vanish for $`a,b\ge2`$, and
$`\partial(\sigma\zeta_b)/\partial\zeta_a=\sigma\delta_{ab}+\zeta_a\zeta_b\,\sigma_m/m`$
is $`\sigma+m\sigma_m`$ for $`a=b=1`$, $`\sigma`$ for $`a=b\ge2`$ and 0
otherwise. So $`\partial V`$ is the direct sum of $`\partial V^{(1)}`$ and
$`\sigma\cdot1_{k-1}`$. $`\square`$

Hence, with $`w:=m(1+i\sigma)`$ and polar coordinates in $`\zeta`$,

```math
\int_{\mathbb R^{4+k}}h\,\det\nolimits_{4+k}(1+i\partial V)\,d^4x_0\,d^k\zeta
=\frac{2\pi^{k/2}}{\Gamma(k/2)}\int_{\mathbb R^4\times(0,\infty)}h\;w^{k-1}\,\det\nolimits_5\big(1+i\partial V^{(1)}\big)\,d^4x_0\,dm , \tag{A.2}
```

as an identity between the integrands after integration over the angles.
This is the formula of section 12.C; the step from $`d^k\zeta`$ to
$`w^{k-1}dw`$ there is Lemma A.8.

**Non-integer dimension.** For $`D=4+2\eta`$ the integral over the contour
is defined (section 12.C) as the right side of (A.2) with $`k=2\eta`$:

```math
I_\eta[h]:=\frac{2\pi^\eta}{\Gamma(\eta)}\int_{\mathbb R^4\times(0,\infty)}h\big(x_0+iV_4,\ w\big)\;w^{2\eta-1}\,\det\nolimits_5\big(1+i\partial V^{(1)}\big)\;d^4x_0\,dm ,
\qquad w=m\,(1+i\sigma(x_0,m)),
```

with $`h`$ depending on $`w`$ through $`w^2`$ in place of $`\zeta\!\cdot\zeta`$,
and the principal power. The map $`(x_0,m)\mapsto(x_0+iV_4,w)`$ is the map
$`\hat x\mapsto\hat x+iV(\hat x)`$ of $`k=1`$ restricted to $`\zeta=m\ge0`$.
It is $`C^1`$ up to $`m=0`$ (Proposition A.2 for $`k=1`$), and on $`m=0`$:
$`w=0`$ and $`\partial_mV_4=0`$. By Corollary A.4 for $`k=1`$:

```math
\operatorname{Re}w=m>0,\qquad|\arg w|\le\arctan\sigma_*,\qquad(1+\sigma_*^2)^{\eta-\frac12}\le\big|(1+i\sigma)^{2\eta-1}\big|\le1,\qquad(1-J)^5\le\big|\det\nolimits_5\big|\le(1+J)^5 ,
```

with $`\sigma_*=\min(J,\max(4\nu,\kappa'))`$ and $`0<\eta<\tfrac12`$. So the
modulus of the integrand of $`I_\eta`$ lies between two constant multiples
of $`|h|\,m^{2\eta-1}`$:

```math
\frac{2\pi^\eta}{\Gamma(\eta)}(1-J)^5(1+\sigma_*^2)^{\eta-\frac12}\,|h|\,m^{2\eta-1}\ \le\ \big|\text{integrand}\big|\ \le\ \frac{2\pi^\eta}{\Gamma(\eta)}(1+J)^5\,|h|\,m^{2\eta-1}. \tag{A.3}
```

Section 10 says "the Jacobian is bounded by (E)". That covers
$`\det_5`$. The radial factor is treated in sections 11 and 12.C
("$`|w^{2\eta-1}|\le m^{2\eta-1}`$"), which is the upper half of the bound
above; section 10 itself does not define the integral it bounds.

**The measure.** Put $`d\mu_\eta=d^4x_0\,m^{2\eta-1}dm`$. Two identities,
for functions of the variables shown:

```math
\text{in a frame:}\quad d\mu_\eta=\frac{|D_j|}2\,d\alpha\,d\beta\,d^2y_\perp\,m^{2\eta-1}dm\ \longrightarrow\ \frac{\pi|D_j|}{4\eta}\;d\alpha\,d\beta\;\hat\rho^{\,\eta}d\hat\rho\qquad\text{for }f(\alpha,\beta,\hat\rho),
```
```math
\text{about }c:\quad d\mu_\eta=d\tau\,d^3\xi\,m^{2\eta-1}dm\ \longrightarrow\ 2\pi\,B(\eta,\tfrac32)\;d\tau\;s^{2+2\eta}ds\qquad\text{for }f(\tau,s),\ s=|\hat\xi| .
```

(First: $`d^4x_0=\tfrac{|D_j|}2d\alpha\,d\beta\,d^2y_\perp`$ because the Gram
determinant of $`p_{j-1},p_j`$ is $`-D^2/4`$; $`d^2y_\perp=\pi\,d\rho`$;
$`\rho=\hat\rho\cos^2\chi`$, $`m=\sqrt{\hat\rho}\sin\chi`$ gives
$`d\rho\,m^{2\eta-1}dm=\hat\rho^\eta\cos\chi\sin^{2\eta-1}\chi\,d\hat\rho\,d\chi`$
and $`\int_0^{\pi/2}\cos\chi\sin^{2\eta-1}\chi\,d\chi=\tfrac1{2\eta}`$. Second:
$`|\vec\xi|=s\cos\chi`$, $`m=s\sin\chi`$ and
$`\int_0^{\pi/2}\cos^2\chi\sin^{2\eta-1}\chi\,d\chi=\tfrac12B(\eta,\tfrac32)`$.
With the prefactor, $`\tfrac{2\pi^\eta}{\Gamma(\eta)}2\pi B(\eta,\tfrac32)`$
is the area of the unit sphere in $`3+2\eta`$ dimensions.) So "the
transverse measure is $`\rho^\eta d\rho`$ times a finite angular measure"
in section 10 is exact with $`\hat\rho`$, and "the factor $`r^{2\eta}`$ from
the transverse measure" at infinity stands for $`s^{2+2\eta}ds`$ in place
of $`s^2ds`$.

**Lemmas 8 and 8′.** They are statements about one-dimensional integrals
and do not involve the field. With the first identity they read, for
$`\eta'>0`$ and for $`0<|\operatorname{Re}p|<1`$:

```math
\int_{S_j^\pm}\frac{\hat\rho^{\,\eta'-\eta}\,d\mu_\eta}{\hat\rho\,\max(\hat\rho,|\alpha|)\max(\hat\rho,|\beta|)}
=\frac{\pi|D_j|}{4\eta}\int\!\!\int d\alpha\,d\beta\int_0^{\rho_1}\frac{\hat\rho^{\,\eta'}d\hat\rho}{\hat\rho\,\max\,\max}
\le C\int_0^{\rho_1}\hat\rho^{\,\eta'-1}\big(1+\log^+\tfrac1{\hat\rho}\big)^2d\hat\rho<\infty ,
```
```math
\int_{S_j^\pm}\frac{d\mu_\eta}{\hat\rho^{\,1\mp\operatorname{Re}p}\max(\hat\rho,|\alpha|)^{1\pm\operatorname{Re}p}\max(\hat\rho,|\beta|)^{1\pm\operatorname{Re}p}}
\le C_p\int_0^{\rho_1}\hat\rho^{\,\eta-1-|\operatorname{Re}p|}d\hat\rho ,
```

the last finite if and only if $`|\operatorname{Re}p|<\eta`$; for
$`|\operatorname{Re}p|\ge\eta`$ the left side is infinite as well. The
proofs of section 10 apply:
$`\int_{-1}^1d\alpha/\max(\hat\rho,|\alpha|)=2(1+\log\tfrac1{\hat\rho})`$ for
$`\hat\rho\le1`$ and $`2/\hat\rho`$ for $`\hat\rho\ge1`$; and
$`\int_{-1}^1d\alpha/\max(\hat\rho,|\alpha|)^a\le2a\hat\rho^{1-a}/(a-1)`$ for
$`a>1`$, $`\le2/(1-a)`$ for $`0\le a<1`$, $`\hat\rho\le1`$. On the strips
$`|\alpha|,|\beta|\le1`$.

**Theorem A.9 (absolute integrability, $`D=4+2\eta`$).** Assume the
conditions of section 9 (with (S3′)) and $`0<\eta<\tfrac12`$. For a weight
of polynomial growth in $`L`$, and for $`z^p`$ with
$`|\operatorname{Re}p|<\eta`$, the integrand of $`I_\eta`$ is absolutely
integrable. Dominating functions, to be multiplied by the constant of
(A.3) and by $`m^{2\eta-1}`$:

1. *On the strips.* By Lemma 7,
   $`\prod|X_i|^{-1}\le C_S\,\nu^{-3}\delta_0^{-1}\big/\big[\hat\rho\max(\hat\rho,|\alpha|)\max(\hat\rho,|\beta|)\big]`$
   with $`C_S=16/[\min(1,|D|b_0/2)\min(1,|D|/2)]`$. Each $`|X_i|`$ lies between
   $`\tfrac\nu4\hat\rho`$ and a constant there, so
   $`(1+|L|)^q\le C\hat\rho^{-\eta/2}`$; Lemma 8 with $`\eta'=\eta/2`$. For
   $`z^p`$: Lemma 7 bounds each factor, the exponents $`1\pm\operatorname{Re}p`$
   being positive, and Lemma 8′ applies.
2. *On $`K=\{r\le2R\}`$ minus the interiors of the strips.* $`K`$ is compact
   (as a subset of $`\{m\ge0\}`$), the $`X_i`$ are continuous and do not
   vanish on it (Proposition 6(3) for $`k=1`$ and Lemma A.6 (4)); so $`|h|`$
   is bounded on $`K`$, and $`\mu_\eta(K)<\infty`$ because $`2\eta-1>-1`$.
   The bound is not explicit.
3. *For $`r\ge2R`$.* By Lemma 9,
   $`\prod|X_i|^{-a_i}\le\big(c_\infty\kappa'\,r\max(1,|\varsigma|)\big)^{-4}`$
   (the exponents are positive and sum to 4), and $`|X_i|\le Cr^2`$, so
   $`(1+|L|)^q\le C(1+\log r)^q`$. With the second identity and $`r\ge s`$,
   $`\int d\tau\max(1,||\tau|-s|)^{-4}\le\tfrac{16}3`$:

```math
\int_{r\ge2R}\frac{(1+\log r)^q\,d\mu_\eta}{r^4\max(1,|\varsigma|)^4}\le C\int^\infty s^{2\eta-2}(1+\log s)^q\,ds<\infty\qquad\text{for }\eta<\tfrac12 .
```

$`\square`$

**Integer $`k\ge1`$.** The bounds 1 to 3 hold pointwise for every $`k`$,
and the strips and $`K`$ have finite integrals for every $`k\ge1`$. The
part $`r\ge2R`$ does not: the measure is a constant times
$`d\tau\,s^{2+k}ds`$ and the dominating function integrates to
$`\int^\infty s^{k-2}ds=\infty`$. The integrand itself is not absolutely
integrable either: on $`\{r\ge2R,\ |\varsigma|\le1\}`$,
$`|n_i^2|\le|y^2|+3\Delta r\le(\sqrt2+3\Delta)r`$ and
$`|X_i|\le(1+\kappa')^2|n_i^2|+2\kappa'(1+\kappa')|n_i||u|+\kappa'^2|u|^2\le C_1r`$,
so $`\prod|X_i|^{-1}\ge(C_1r)^{-4}`$ on a set whose part in
$`S\le s\le2S`$ has measure of order $`S^{3+k}`$, and
$`|\det|\ge(1-J)^{4+k}`$: each dyadic shell contributes at least a constant
times $`S^{k-1}`$. The same computation in the reduced picture gives
$`S^{2\eta-1}`$ per shell: the restriction $`\eta<\tfrac12`$ is sharp. The
contour is built for $`4<D<5`$.

So the sentence of section 11, "Lemma 5, Lemmas P and Q … and sections 4,
9 and 10 hold verbatim", is correct for the pointwise statements of
section 10 (Lemmas 6, 7, 9) for every $`k`$, and for its integrals in the
reduced picture with $`0<\eta<\tfrac12`$; it is not correct for the
integral over $`\mathbb R^{4+k}`$ with integer $`k\ge1`$.

**Lemma 15, as far as it concerns the field.** Its proof uses: (i)
$`\operatorname{Re}w=m>0`$, which is $`\sigma`$ real; (ii) Lemma 10(c) for
points $`(x_0,m)`$, which is Lemma 10(c) for $`k=1`$; (iii) on the face
$`m=\varepsilon`$, $`dw=i\varepsilon(\sigma\,d\lambda+\lambda\,d\sigma)`$ and
the bound of the form by $`\varepsilon^{2\eta}(|\sigma|+|\nabla_{x_0}\sigma||V_4|)|h|`$
up to a constant. The factor in brackets is bounded on $`\mathbb R^5`$:
$`|\sigma|\le\max(4\nu,\kappa')`$, and by Lemma A.1

```math
|\nabla_{x_0}\sigma|\,|V_4|\le\Big[\frac3{2R}(4\nu+\kappa')+\frac{12\nu(2R+\Delta)}{\delta_0}+\frac{7.5\kappa'}R\Big]v\quad(r\le2R),\qquad
\le7.5\,\kappa'^2\Big(1+\frac{\tau_0}{2R}\Big)\quad(r\ge2R).
```

The text of section 12.C does not state that this factor is bounded. The
analytic part of Lemma 15 (the bounds on $`h`$ for $`\varphi>0`$) is not
examined here.

**The family $`\lambda V`$.** Theorem 13.3 of CUSP_LOCAL_MODEL uses (D)
for the fields $`\lambda V`$, $`0<\lambda\le1`$. It holds with the same
$`e`$: $`\operatorname{Im}X_i^\lambda=2\lambda V\!\cdot n_i`$ has the sign of
$`\operatorname{Im}X_i`$; in the proof of (D) in GATE_6_PHASE 9.8 the
frame term is multiplied by $`\lambda`$, $`|\lambda^2V^2|\le v^2`$, and
Lemma F holds with $`\lambda\kappa'`$ for $`\kappa'`$. Proposition 6(3)
holds for $`\lambda V`$ by the same case distinction.

### A.10 Summary

| Statement | Holds in $`\mathbb R^{1,3+k}`$ for all $`k\ge0`$ | Constants | Where the four-dimensional text needed completing |
| --- | --- | --- | --- |
| $`V`$ is $`C^1`$ | yes, on all of $`\mathbb R^{4+k}`$ (A.2) | none | section 2 states it in one sentence; the sentence is inexact for $`\Theta_\pm`$ at $`c`$ |
| (E), $`\lVert\partial V\rVert\le J`$; item 5; Lemma 10(b) | yes (A.3, A.4) | $`J`$ = `jacobian_bound`, literally; an upper bound | nothing |
| (G), Lemma 6 | yes (A.3) | $`\theta`$, literally; upper bound | nothing; code key is `F_theta_small` |
| (F), item 4 | yes, in the form of Proposition A.5 | $`c=\tfrac12`$; uses $`\theta\le1`$ | the statement and the proof ("near a cusp", "up to the negligible $`\lvert V\rvert^2`$") |
| (S), Lemma 7 | yes, with (S3′) | $`b_0,a_1,\rho_1`$, literally; (S3′) has $`2a_1P`$ | (S3): factor 2; "because $`\nu`$ is small"; the mirror statement on $`S_j^-`$ |
| (I), Lemma 9 | yes (A.6) | $`c_u,\omega`$, literally; $`c_\infty=2\min(1,\omega)/(1+3\Delta)`$ | $`\kappa'\le\tfrac14`$ is used and not listed; $`c_\infty`$ is not given |
| Lemma Q, (Q1), (Q3) | yes (A.7) | $`\mu,\mu_W,\mu_Q,K`$, literally; upper bounds | a misprint ($`c`$ for $`c_\mp`$) |
| (Q4), Lemma 10 (a) to (d) | yes (A.8) | $`\varphi_0,c_J`$, literally | nothing (the text now excludes $`n=0`$ in (c) and has $`v^2`$ in $`\varphi_0`$) |
| Lemmas 8, 8′ | yes; they do not involve the field | none | $`\hat\rho\le1`$ and $`\lvert\alpha\rvert,\lvert\beta\rvert\le1`$ on the strips are used silently |
| Section 10, absolute integrability | for $`D=4+2\eta`$, $`0<\eta<\tfrac12`$: yes (Theorem A.9). For integer $`k\ge1`$: no, the integral over $`r\ge2R`$ diverges | constants of (A.3) | the integral is not defined in section 10; the radial factor; the measure at infinity; the scope of "hold verbatim" in section 11 |
| Section 12.C: reduction to $`(x_0,m)`$; face $`m=0`$ | yes (Lemma A.8; bound after Theorem A.9) | $`\lvert\sigma\rvert\le\max(4\nu,\kappa')`$ | the factorisation of the determinant; boundedness of $`\lvert\sigma\rvert+\lvert\nabla\sigma\rvert\lvert V_4\rvert`$ |
| Lemma 5, (H1), (A), (C0) to (C3), (D), Proposition 6(3) | yes | literally | GATE_6_PHASE 9.8 |

### A.11 Numerical tests

The field in $`\mathbb R^{1,3+k}`$ was evaluated in 130-digit decimal
arithmetic with exactly null edges (the implementation of GATE_6_PHASE
9.6, extended by the Jacobian $`\partial V`$ and the gradients of
$`m_j,g,\Theta_\pm,\sigma`$, all by central differences with step
$`10^{-45}`$). The constants were recomputed in decimal from the formulas
of A.1 and agree with `feynman_contour.certificate` to $`10^{-9}`$
relative at every contour.

Contours (12): default constants in $`(-,-)`$, $`(+,-)`$, $`(-,+)`$ at angle
1.1; `tuned_contour` in $`(-,-)`$ at 0.3 and 2.8, $`(-,+)`$ at 2.9,
$`(+,-)`$ at 3.05 and 0.05; and four members of the scaled family of
GATE_6_PHASE 7.1 ($`\delta_0=\tfrac3{64}|D'|`$,
$`\kappa=\nu=2^{-20}\delta_0|D'|`$, $`\kappa'=2^{-9}|D'|^{1/2}`$,
$`R=\tau_0=9`$): $`(-,-)`$ at distance $`d=0.05`$ from the end $`\pi`$ and at
$`d=0.01`$ from the end 0, $`(+,-)`$ at $`d=0.01`$, $`(-,+)`$ at $`d=0.05`$
(at $`d=0.01`$: $`\delta_0=4.7\times10^{-6}`$,
$`\kappa=\nu=4.5\times10^{-16}`$). The certificate passes at all twelve,
and so do (S3′), $`\kappa'\le\tfrac14`$, $`v\le1`$, $`\rho_1\le1`$,
$`\iota_2<\delta_0/6`$, $`\nu\max|D|\le4\delta_0`$.

Points: generic; on the null lines through adjacent cusps and their
extensions; on the cones in $`\mathbb R^{1,3+k}`$ at distances
$`10^{-3}R`$ to $`10^3R`$; in the frame of each cusp with coordinates scaled
by $`\delta_0`$; inside the strips $`S_j^\pm`$, including their faces,
edges and corners and, in nearly half of the cases, on or next to one of
the three near cones; within a small distance of the edge segments; at
$`r=R,2R`$ and $`|r_i|=\delta_0(1+t)`$; in the wedge
$`0.15\le|\tau|/|\hat\xi|\le0.6`$; and for $`r\ge2R`$ up to $`2000R`$ with
$`|\tau|-|\hat\xi|`$ between $`10^{-8}`$ and $`10^2`$ in modulus or zero. The
extra coordinates are zero, tiny ($`10^{-30}R`$), comparable with the
other small lengths, or large ($`m^2`$ up to $`2.6\times10^8`$).

Main run: 379 872 points in 24 runs (188 756 with $`r\le R`$, 80 216 in the
blend zone, 107 489 with $`r\ge2R`$; 3 411 on an edge, where only the
identities are tested): 259 650 with $`k=1`$ on all twelve contours,
57 682 with $`k=2`$ on four, 24 043 with $`k=3`$ on two, 38 497 with $`k=0`$
on two. The Jacobian was formed at every second point. A second run of
160 245 points ($`k=1`$, the seven contours with a timelike diagonal)
repeated the tests of Lemma Q, and a third of 110 454 points repeated
those of Lemma 10 at $`\varphi_0`$. No statement was violated.

| Statement | Tests | Result |
| --- | --- | --- |
| (E): $`\lVert\partial V\rVert\le J`$ | 189 945 Jacobians | largest $`\lVert\partial V\rVert/J`$: 0.026 for $`r\le R`$, 0.097 in the blend zone, 0.097 for $`r\ge2R`$ |
| Lemma A.1: $`\lVert\partial V_j\rVert\le\lambda_0`$; $`\lvert\nabla m_j\rvert\le3\lvert n_{j+2}\rvert/\delta_0`$; $`\lvert\nabla g\rvert\le\tfrac3{2R}`$; $`\lvert\nabla\Theta_\pm\rvert\le7.5/r`$ | 189 945 each (four frames, four weights) | largest ratios 0.67, below 1, below 1, 0.91 |
| Proposition A.3: $`\lVert\partial V_{\rm in}\rVert\le j_{\rm in}`$ ($`r<2R`$); $`\lVert\partial V_{\rm out}\rVert\le j_{\rm out}`$ ($`r>R`$); the bound by zone | 136 079; 94 008; 189 945 | largest ratios 0.11; 0.69 |
| Corollary A.4: $`\lvert V\rvert\le J\lvert n_i\rvert`$; $`(1-J)^N\le\lvert\det\rvert\le(1+J)^N`$; $`V_\zeta=\sigma\zeta`$, $`\lvert\sigma\rvert\le\min(J,\max(4\nu,\kappa'))`$ | 379 872; 189 945; 341 375 | $`\lvert\lvert\det\rvert-1\rvert\le1.2\times10^{-4}`$ |
| Lemma 6: sign of $`\operatorname{Im}X_i`$, $`\lvert V^2\rvert\le\tfrac\theta2\lvert\operatorname{Im}X_i\rvert`$, $`\lvert X_i\rvert\ge\tfrac12\max`$, $`\lvert\operatorname{Im}X_i\rvert\ge2\nu\hat\rho_j`$ | 303 704 pairs $`(\hat x,i)`$ | largest $`\lvert V^2\rvert/(\tfrac\theta2\lvert\operatorname{Im}\rvert)`$: 0.073; smallest $`\lvert X_i\rvert/\max`$: 1.00 |
| $`\lvert V_j\rvert^2\le64\kappa^2P^2\Psi_j+2\nu^2B^2\hat\rho_j`$ | 1 519 488 | |
| Proposition A.5 (item 4) | 437 893 pairs | smallest $`\lvert X_i\rvert/(\nu\max(\hat\rho,\lvert q_i\rvert))`$: 2.00 (bound $`\tfrac12`$) |
| $`N_j`$: only the frame $`j`$ on, bounds on $`\alpha,\beta,\hat\rho`$ | 61 542 | |
| Lemma A.6 (1): $`r\le\Delta+2a_1P+B\sqrt{\rho_1}\le R`$ on the strips | 54 199 strip points | largest $`r/R`$: 0.13. Largest $`(r-\Delta)/(a_1P+B\sqrt{\rho_1})`$: 1.40, so the certificate's expression is exceeded on the strips |
| Lemma A.6 (2), (3): near invariants $`\le\delta_0`$; $`\lvert r_{j+2}\rvert\ge2\delta_0`$; weights | 54 199 | largest near invariant $`0.127\,\delta_0`$; smallest $`\lvert r_{j+2}\rvert`$: $`3.8\,\delta_0`$ |
| Lemma A.6 (4): points near an edge are inside a strip | 21 866 | |
| Lemma 7, four bounds, on $`S_j^+`$ and $`S_j^-`$ | 54 199 | smallest ratios of the two sides: 2.00, 8.0, 8.0, 3.8 |
| Lemma 7, third bound, case $`\lvert r\rvert>\delta_0`$ | 26 395 | |
| far invariant $`r_{j+2}=r_j+D'(1+\alpha-\beta)-2\hat y_\perp\!\cdot p_{j+1}`$ | 1 519 488 | identity |
| Lemma 9: (I1); case $`\lvert r_i\rvert\ge\omega r`$; case $`\lvert r_i\rvert<\omega r`$ with $`\lvert\tau\rvert\ge\tfrac12\lvert\hat\xi\rvert`$, $`n\!\cdot u\ge c_ur`$; $`\lvert n^2-y^2\rvert\le3\Delta r`$ | 429 956 pairs; 319 331; 110 625 | smallest $`\lvert\operatorname{Re}X_i\rvert/\lvert r_i\rvert`$: 0.9999; smallest $`n\!\cdot u/(c_ur)`$: 5.0 |
| Lemma 9: $`\lvert X_i\rvert\ge c_\infty\kappa'\max(r,\lvert y^2\rvert)`$ | 429 956 | smallest $`\lvert X_i\rvert/(\kappa'\max(r,\lvert y^2\rvert))`$: 4.9, against $`c_\infty`$ between 0.22 and 0.24 |
| Lemma A.7 (1), (2), with their steps | 307 224 pairs (and 179 260 in the second run) | largest $`\lvert V^2\rvert/(\mu_Q\lvert\operatorname{Im}X_i\rvert)`$: $`9\times10^{-5}`$ for $`r\le R`$, 0.18 in the blend zone |
| Lemma A.7 (3), with its steps | 429 956 pairs | the excluded configuration never occurs |
| Lemma Q: $`\lvert\arg z\rvert\le3\pi-0.3`$; $`(-,-)`$: $`\lvert\arg z\rvert\le2\pi+4e`$ | 206 124; 170 337 points | largest $`\lvert\arg z\rvert/\pi`$: 2.000 |
| Lemma Q, the premise $`\operatorname{Re}X_c>0>\operatorname{Re}X_{c\pm1}`$ | 316 460 pairs (second run) | never met beyond rounding; the chain of the proof was therefore not exercised |
| Lemma 10(a) | 4 517 532 | identity, to $`10^{-85}`$ |
| Lemma 10(c), $`\lambda=1`$ and 0.37, at $`\varphi=\delta_0/(8(2R+\Delta+1)^2)<\varphi_0`$ and $`10^{-6}`$ times it: the three cases | 3 786 084; 507 060; 224 388 | smallest $`\lvert Y\rvert/\delta_0`$ in the second case: 1.00 (bound $`\tfrac14`$) |
| Lemma 10(a), (c), (d) at $`\varphi=\varphi_0`$ itself (a further run, six contours, $`k=1`$) | 110 454 points | no violation; the same smallest ratios |
| Lemma 10(d) | 607 408 | smallest ratio 1.00 (bound $`c_J\approx0.1`$) |
| (D) on $`V`$; (D) and no zero on $`\lambda V`$, $`\lambda=0.3,0.7`$ | 1 505 844; 752 922 | |
| Lemma 15: $`\lvert\nabla_{x_0}\sigma\rvert\lvert V_4\rvert`$ against its bound | 170 696 | largest ratio 0.53 |
| Theorem A.9, strips: integrand with radial factor ($`\eta=\tfrac14`$) and $`\lvert\det\rvert`$ against the dominating function | 25 577 | largest ratio $`8\times10^{-16}`$ |
| Theorem A.9, $`r\ge2R`$: the same | 53 866 | largest ratio $`4\times10^{-11}`$ |
| Theorem A.9, on $`K`$ | 194 817 points | no zero; smallest $`\min_i\lvert X_i\rvert`$ found: $`3\times10^{-35}\delta_0`$ |

The ratios in the last three rows are small because the dominating
functions multiply four separate lower bounds; each bound is nearly
attained somewhere (Lemma 7: factors 2 and 8), not all at one point. On
$`K`$ the invariants become very small just outside the ends of the
strips, on the continuation of a null line, where
$`|X_i|\approx\kappa|D|\Psi`$ with $`\Psi\approx a_1^3/3`$; the bound on $`K`$
is finite and tiny.

*Continuous differentiability.* On each of the following sets 80 base
points were taken on each of four contours ($`k=1,1,2,3`$), and
$`\partial V`$ was compared at three points $`10^{-25}R`$ apart along a
random direction through the base point:
$`|r_i|=\delta_0`$; $`|r_i|=2\delta_0`$; $`r=R`$; $`r=2R`$;
$`|\tau|/|\hat\xi|=\tfrac14`$; $`=\tfrac12`$; $`\ell_k(P_j)=0`$; $`=1`$;
$`\zeta=0`$; the transverse origin of a frame; the time axis through
$`c`$ with $`r>R`$; $`c`$; a cusp; an edge. The largest change of
$`\partial V`$ is $`4\times10^{-19}J`$, where $`\|\partial V\|`$ itself is up to
$`0.08J`$. With the smoothstep replaced by a linear ramp (a control) the
change across the first six sets is between $`10^{-4}J`$ and
$`3\times10^{-2}J`$, of the size of $`\partial V`$, and unchanged on the
others.

*Lemma A.8.* For $`k=2,3`$ on three contours (about 235 points each):
$`\det_{4+k}(1+i\partial V)`$ equals $`(1+i\sigma)^{k-1}\det_5`$ of the
$`k=1`$ field at $`(x_0,|\zeta|)`$ to $`5\times10^{-16}`$ relative, and the
$`X_i`$ agree exactly. The two measure identities and the constant at
infinity were checked by quadrature at $`\eta=0.1,0.25,0.45`$, and the
one-dimensional integrals of Lemmas 8 and 8′ at three values of
$`\hat\rho`$ (the bounds of Lemma 8′ are attained to 1% at
$`\hat\rho=10^{-6}`$).

*Divergence for integer $`k`$.* With the repository's
`displaced_extended` in float64 (default $`(-,-)`$, $`k=1`$) the integral of
$`m^{2\eta-1}/\prod|X_i|`$ over the shells $`S\le|\hat\xi|\le2S`$ was
estimated by Monte Carlo (30 000 points per shell). For $`2\eta=1`$, that
is one integer extra dimension: $`127,113,129,119,127`$ ($`\pm6`$) at
$`S=16,64,256,1024,4096`$; the shells do not decrease. For
$`\eta=\tfrac14`$ the same numbers times $`\sqrt S`$ are
$`236,250,236,255,222`$: the shells decrease like $`S^{2\eta-1}`$.

The programs are not part of the repository.

### A.12 Not covered

- The analytic statements of sections 11 and 12 beyond what is written
  above: Proposition 8 steps 1 to 6, Lemmas 11 to 14, the bounds on $`h`$
  for $`\varphi>0`$ in Lemma 15. Lemma 10(d) was read and tested, not
  rewritten.
- The bound on $`K`$ in Theorem A.9 comes from compactness and is not
  explicit. A dominating function uniform in $`\varphi`$ (Lemma 12) is not
  treated.
- The chain of implications in the proof of Lemma Q after the premise
  $`\operatorname{Re}X_c>0>\operatorname{Re}X_{c\pm1}`$ was not exercised
  numerically, because no sample point satisfies the premise. Its parts
  (Lemma A.7) were tested.
- (S3′) was evaluated in floating point at twelve contours and derived
  from (S0) and (C2) for the planar family in the certificate's
  normalisation; the interval covers were rerun with the corrected line
  afterwards (all pass).
- The tests use $`k\le3`$ and twelve contours; the Jacobian is by finite
  differences, not by an independent analytic formula. Non-integer
  dimension is tested through $`k=1`$ and the two factors of (A.3) only;
  no integral over the contour was computed.
- Nothing here bounds the integral uniformly as the square degenerates;
  the constants of Lemma 7, Lemma 9 and (A.3) depend on the square.
- The programs behind the figures of A.11 are not part of the repository.
  Two of the checks are repeated by repository tests on the float64
  field: the corrected (S3′) at the corners of the strips, with the
  earlier expression exceeded
  (`test_strips_lie_in_the_inner_zone_with_the_corrected_bound`), and the
  factorisation of Lemma A.8 for $`k=2`$
  (`test_radial_reduction_of_the_jacobian_in_extra_dimensions`).
- The review described in the status paragraph is automated; no
  specialist has read this appendix.
