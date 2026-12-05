# Gate 6: bounds, regulators and the remaining cases

This document supplies the three items left open by
[GATE_6_CLOSURE.md](GATE_6_CLOSURE.md), section 8:

1. error bounds for the local statement;
2. the relation between the local statement and the double pole in
   dimensional regularisation;
3. the cusps, kinematic regions and weight that were covered there by
   symmetry only.

It also **corrects** one statement of that document (section 4 below).

**Status.** Item 3 is complete: it is computed, not inferred, and the
regularity of the two-loop weight at $`z=-1`$ is proved exactly. Item 1 has
two lemmas with proofs and identifies a limitation of hard cutoffs. Item 2
rests on the published Mellin–Barnes evaluation, a uniform bound (Lemma 4)
and a Mellin superposition (Lemma 3); it does not use the pinch analysis of
Proposition 5. It is conditional on the certificate of the contour, which
is verified in interval arithmetic over a range of squares (GATE_6_CONTOUR
section 9). The integration contour these need is
constructed in [GATE_6_CONTOUR.md](GATE_6_CONTOUR.md), which also gives an
elementary proof of Lemma 4. Nothing here has been reviewed by a specialist.

Code: `src/geocusp/lorentzian_edges.py`. Tests: `tests/test_gate6_bounds.py`
(71 tests). Example 62: `examples/lorentzian_all_cusps.py`.

## 1. Setting

Metric $`(+,-,-,-)`$; edges $`p_i=x_{i+1}-x_i`$; $`s=x_{13}^2`$,
$`t=x_{24}^2`$, $`u=-s-t`$. Near the cusp $`x_i`$ write
$`x_0=x_i+\alpha p_{i-1}+\beta p_i+y_\perp`$, $`\rho=|y_\perp|^2`$, and let
$`D=2p_{i-1}\!\cdot p_i`$ (equal to $`s`$ at cusps 2, 4 and $`t`$ at cusps
1, 3) and $`D'`$ the other diagonal. Then **exactly**

```math
x_{0,i}^2=w,\qquad
x_{0,i-1}^2=w+c_-,\qquad
x_{0,i+1}^2=w+c_+,\qquad
x_{0,i+2}^2=D'(1+\alpha-\beta)+w+2\sqrt{\rho D'u/D}\,\cos\theta ,
```

```math
w=\alpha\beta D-\rho,\qquad c_-=\beta D,\qquad c_+=-\alpha D,
```

where $`\theta`$ is the angle of $`y_\perp`$ and $`D'u/D>0`$. The coordinates
$`(\alpha,\beta,\rho,\theta)`$ are global, so this is the exact integrand
everywhere, not an expansion. The test
`test_local_formulas_are_exact_at_every_cusp` checks all four formulas
against explicit vectors at every cusp in every kinematic region.

Every invariant, including $`s`$ and $`t`$, carries $`-i0`$. Hence

```math
\arg z=\pi\,(\tau_2+\tau_4+\tau_s-\tau_1-\tau_3-\tau_t),
\qquad \tau=1\ \text{if timelike},\ 0\ \text{if spacelike}.
```

The kernel is
$`K_f(c_-,c_+)=\int_0^\infty d\rho\,f(L)/[w(w+c_-)(w+c_+)]`$ with
$`w\to w-i0`$, $`J=c_-c_+K_f`$, and on the edge through $`x_i`$ and
$`x_{i+1}`$ the collinear invariant is $`c_+`$ at fixed $`c_-=\beta D`$.

## 2. Item 3: every cusp, every region, and the two-loop weight

**Kinematic regions.** Real null edges summing to zero have exactly one
positive invariant among $`s,t,u`$. The regions are therefore
$`(s,t)=(-,-),(+,-),(-,+)`$.

**Result.** At each of the four cusps, on each of its two edges, in each of
the three regions:

- at a point of the edge segment the jump of $`J`$ across the collinear
  invariant is $`-2\pi i\,M[F]`$;
- on the same null line outside the segment the jump is zero;
- the constant weight gives exactly $`-2\pi i`$ on the segment.

This is 24 edge/region combinations, each checked on and off the segment to
$`10^{-8}`$ with the weight $`z^{0.3}`$, which is not symmetric under
$`z\to1/z`$ and so distinguishes the odd cusps.

The sheets visited differ between cusps and regions:

| Region | Cusps 2, 4 | Cusps 1, 3 |
| --- | --- | --- |
| $`(-,-)`$ | $`\arg z/\pi\in\{-2,-1,0,1\}`$ | $`\{-1,0,1,2\}`$ |
| $`(+,-)`$ | $`\{-1,0,1\}`$ | $`\{-1,0,1,2\}`$ |
| $`(-,+)`$ | $`\{-2,-1,0,1\}`$ | $`\{-1,0,1\}`$ |

In every case $`|\arg z|\le2\pi`$. This bound is used in section 5.

![The phase of z on a slice through the square](figures/phase_map.png)

The figure shows $`\arg z`$ on the contour of GATE_6_CONTOUR on the plane
$`x=0`$, with spacelike diagonals. It changes by $`\pi`$ across each
light cone and reaches $`\pm2\pi`$ between two of them, next to the edge
$`x_1x_2`$ (heavy line).

**The two-loop weight is regular at $`z=-1`$ (Proposition 1).** Put
$`e=1+z`$ with $`\operatorname{Im}e>0`$ and $`\lambda=\log e`$. The inversion
relations

```math
\mathrm{Li}_2(y)+\mathrm{Li}_2(1/y)=-\tfrac{\pi^2}{6}-\tfrac12\log^2(-y),\quad
\mathrm{Li}_3(y)-\mathrm{Li}_3(1/y)=-\tfrac{\pi^2}{6}\log(-y)-\tfrac16\log^3(-y),
```
```math
\mathrm{Li}_4(y)+\mathrm{Li}_4(1/y)=-\tfrac{7\pi^4}{360}-\tfrac{\pi^2}{12}\log^2(-y)-\tfrac1{24}\log^4(-y),
```

applied to $`y=1/(1+z)`$ and $`y=z/(1+z)`$, express $`\bar F^{(2)}`$ through
$`a_n=\mathrm{Li}_n(e)`$, $`b_n=\mathrm{Li}_n(-e/(1-e))`$ and
$`c=\log(1-e)`$, all analytic at $`e=0`$, and through $`\lambda`$, with
$`\log(-1/e)=i\pi-\lambda`$, $`\log((1-e)/e)=c-\lambda`$ and
$`\log z=i\pi+c`$. Expanding (`f2_expansion_at_minus_one`):

- the coefficients of $`\lambda^4`$ and $`\lambda^3`$ vanish identically;
- the coefficient of $`\lambda^2`$ is $`\tfrac23(2a_2+2b_2+c^2)`$ and that of
  $`\lambda`$ is $`-\tfrac23(c+i\pi)(2a_2+2b_2+c^2)`$;
- $`2a_2+2b_2+c^2=2\,[\mathrm{Li}_2(e)+\mathrm{Li}_2(-e/(1-e))+\tfrac12\log^2(1-e)]=0`$
  by Landen's identity (its derivative vanishes and it is zero at $`e=0`$).

So $`\bar F^{(2)}`$ equals the $`\lambda^0`$ coefficient, which is analytic at
$`e=0`$, with value $`11\pi^4/45`$. This is exact. It extends
$`\bar F^{(2)}`$ through $`z=-1`$; for $`\operatorname{Im}e<0`$ the extension
is the sheet with $`\operatorname{Im}L>\pi`$, which the test compares with
the independent continuation formula to $`10^{-18}`$. By reflection the same
holds on the lower lip. The singularities over $`z=-1`$ therefore lie at
$`\operatorname{Im}L=\pm3\pi`$ and beyond, and
$`f^{(2)}(L)=\bar F^{(2)}(e^L)`$ is holomorphic for
$`|\operatorname{Im}L|<3\pi`$.

An independent review redid this algebra in computer algebra, with the
inversion relations generated from Bernoulli polynomials, and confirmed the
vanishing coefficients, the branch choices and the value; the published
formula minus the $`\lambda^0`$ coefficient is below $`10^{-26}`$ at nine
points. Holomorphy on the whole strip also uses that the continued
polylogarithms are singular only at $`e\in\{0,1,\infty\}`$.

As an independent numerical check, the continuation across $`-1<z<0`$ and
the continuation across $`z<-1`$ agree to $`10^{-23}`$ at every point tested.

With this continuation the edge chain gives

```math
\frac{\text{jump}}{-2\pi i}=-71.43333342=-\frac{11\pi^4}{15}
\quad\text{on the segment},\qquad
\approx10^{-7}\quad\text{off it},
```

at cusps 1 and 2. This is the value that yields
$`\Gamma^{(3)}_{\rm cusp}=44\pi^4/45`$. The three-loop coefficient therefore
comes out of the Lorentzian edge chain as well as out of the circle mean.

## 3. Item 1: bounds

Assume $`f`$ is holomorphic on the strip $`|\operatorname{Im}L|<2\pi+\delta`$
with $`|f|+|f'|+|f''|\le A(1+|L|)^k`$ there.

**Lemma 1 (collinear limit).** Fix $`\eta>0`$. For
$`\eta\le\beta\le1-\eta`$ and $`r=|c_+/c_-|\le\tfrac12`$,

```math
\big|J(c_-,c_+)-J(c_-,0^\pm)\big|\le C\,A\,r\,(1+\log(1/r))^{k+1},
```

with $`C`$ depending on $`\eta`$, $`k`$, the tilt of the contour and the
ratios of $`s,t`$ only.

*Proof.* Put $`w=c_+u`$. Then

```math
J=-\int_\Gamma\frac{du}{u(u+1)}\;\frac{f\big(L_0(u)-\sigma\log(1+ru)\big)}{1+ru},
```

where $`L_0`$ depends on $`c_+`$ only through its sign, and $`\Gamma`$ is a
ray from $`u_0=-\beta`$ at a fixed angle to the real axis. On $`\Gamma`$:
the distance to the poles $`u=0,-1`$ is at least $`d=\eta\sin\psi`$;
$`|1+ru|\ge m=\tfrac12\sin\psi`$; and
$`|L_0(u)|\le C_0+2\log(1+|u|)+2\log(1/d)`$. The limit $`J(c_-,0^\pm)`$ is
the same integral with $`r=0`$. For $`|u|\le1/r`$,

```math
\Big|\frac{f(L_0-\sigma\log(1+ru))}{1+ru}-f(L_0)\Big|
\le\frac{1}{m}\Big(\sup|f'|\,|\log(1+ru)|+|f|\,r|u|\Big)
\le C_1A\,(1+\log(1+|u|))^k\,r|u| ,
```

and for $`|u|>1/r`$ each term is at most
$`C_2A(1+\log(1+|u|))^k`$. Since $`|u(u+1)|^{-1}\le C_3\min(1,|u|^{-2})`$,

```math
|J-J_0|\le C\,A\Big[r\int_1^{1/r}\frac{(1+\log u)^k}{u}\,du
+\int_{1/r}^\infty\frac{(1+\log u)^k}{u^2}\,du\Big]
\le C\,A\,r\,(1+\log(1/r))^{k+1}.\qquad\blacksquare
```

Consequently, at each interior point of an edge, $`J`$ has one-sided limits
as the collinear invariant tends to zero, approached at the stated rate.
For **any** regulator acting on the collinear invariant alone, the leading
singular term is the jump $`J(c_-,0^+)-J(c_-,0^-)`$ times the regulator's
logarithm or pole. With the result of section 2 this jump is
$`-2\pi i\,M[F]`$ on the segment and $`0`$ off it. The test
`test_lemma_1_error_is_bounded_by_r_times_a_power_of_log` checks the bound at
$`\beta=0.05,0.4,0.8`$ over four decades of $`r`$.

The constant degrades as $`\beta\to0`$: the bound becomes
$`C\,A\,r\,(1+\log(1/r)+\log(1/\beta))^{k+1}`$. This is what one expects, and
section 4 shows it is not an artefact of the proof.

**Lemma 2 (exact fourth propagator).** Let $`J^{\rm ex}`$ be defined with
the exact $`x_{0,i+2}^2`$ of section 1, averaged over $`\theta`$, on the
contour $`\rho=re^{i\psi}`$, $`0\le r\le\rho_{\max}`$, with $`\rho_{\max}`$
small enough that $`|\delta|\le\tfrac12`$ below. Then for $`\beta`$ in the
segment,

```math
\big|J^{\rm ex}-J\big|\le
\frac{C\,A}{(1-\beta)^3\sin^3\psi}\,|c_+|\,
\Big(1+\log\frac{\rho_{\max}}{|c_+|}+\log\frac1\beta\Big)^{k+1}.
```

*Proof.* The ratio of the exact propagator to its edge value is $`1+\delta`$,
$`\delta=\delta_0+\delta_1\cos\theta`$, with

```math
\delta_0=\frac{D'\alpha+w}{D'(1-\beta)},\qquad
\delta_1=\frac{2\sqrt{\rho D'u/D}}{D'(1-\beta)} .
```

It enters through $`G(\delta)=f(L+\sigma\log(1+\delta))/(1+\delta)`$. By
Taylor's theorem $`G(\delta)=f(L)+G'(0)\delta+R`$ with
$`G'(0)=\sigma f'(L)-f(L)`$ and $`|R|\le\tfrac12\sup|G''|\,|\delta|^2`$. The
angular average of $`\delta`$ is $`\delta_0`$, and of $`|\delta|^2`$ at most
$`2|\delta_0|^2+|\delta_1|^2`$. Since $`|\alpha|=|c_+/D|`$,
$`|w|\le\beta|c_+|+r`$ and $`|\delta_1|^2`$ is linear in $`r`$,

```math
\big|\langle G(\delta)\rangle-f(L)\big|\le
\frac{C_1A\,(1+|L|)^k}{(1-\beta)^2}\,\big(|c_+|+r\big).
```

On the contour the distance from $`re^{i\psi}`$ to a real point $`a`$ is at
least $`\sin\psi\,\max(r,|a|)`$. With $`w_0=-\beta c_+`$ this gives
$`|w|\ge\sin\psi\max(r,\beta|c_+|)`$,
$`|w+c_+|\ge\sin\psi\max(r,(1-\beta)|c_+|)`$ and
$`|w+c_-|\ge\tfrac12\sin\psi\,|c_-|`$. Hence

```math
|J^{\rm ex}-J|\le|c_-c_+|\int_0^{\rho_{\max}}
\frac{C_1A(1+|L|)^k(|c_+|+r)}{(1-\beta)^2\,|w||w+c_-||w+c_+|}\,dr
\le\frac{C_2A\,|c_+|}{(1-\beta)^3\sin^3\psi}\int_0^{\rho_{\max}}
\frac{(1+|L|)^k}{\max(r,\beta|c_+|)}\,dr ,
```

using $`(|c_+|+r)/\max(r,(1-\beta)|c_+|)\le2/(1-\beta)`$. On the contour
$`|L|\le C_0+\log(1/\beta)+2|\log(r/|c_+|)|`$, and the integral is bounded by
$`(1+\log(\rho_{\max}/(\beta|c_+|)))^{k+1}`$ up to a constant.
$`\blacksquare`$

The test `test_lemma_2_...` evaluates the two-dimensional integral with the
exact propagator. The difference falls as $`c\log(1/c)`$: $`7.9\times10^{-2}`$,
$`1.5\times10^{-3}`$, $`2.2\times10^{-5}`$ at $`c=10^{-3},10^{-5},10^{-7}`$.
The jump with the exact propagator still tends to $`-2\pi i\,M[F]`$.

**Together.** Lemmas 1 and 2 make the edge statement of GATE_6_CLOSURE a
statement about the exact integrand: at each interior point of each edge the
coefficient of the collinear singularity is $`-2\pi i\,M[F]`$, and it is
zero on the rest of the null line.

## 4. Correction: a hard cutoff is not an admissible regulator

GATE_6_CLOSURE section 7 said that summing the four sign quadrants gives a
density $`2\pi i\,M[F]`$ "in both sectors, and each sector contributes
$`\tfrac12\log^2`$". The first half is correct. The inference to a
$`\log^2`$ with a **hard cutoff** on the collinear invariants is correct
only for weights that stay bounded as $`z\to0,\infty`$.

Where the two collinear invariants are comparable ($`r\sim1`$) the quadrant
sum departs from its collinear limit. For the constant weight the departure
is a fixed function of $`r`$ (it equals 2 at $`r=1`$), and integrates to a
single logarithm. For a growing weight it scales with the weight at the
cutoff $`\Lambda=|D|/|c|`$:

| Weight | $`\big\vert \int\frac{dr}{r}\,[Q(r)-Q_{\rm lim}]\big\vert /2\pi`$ at $`c=10^{-12},10^{-16},10^{-20}`$ | Scaling |
| --- | --- | --- |
| $`\log z`$ | $`44,\ 58,\ 56`$ | $`\propto\log\Lambda`$ |
| $`\log^2z+\pi^2`$ | $`1.2\times10^3,\ 2.2\times10^3,\ 3.1\times10^3`$ | $`\propto\log^2\Lambda`$ |
| $`z^{0.3}`$ | $`6.0\times10^3,\ 9.5\times10^4,\ 1.4\times10^6`$ | $`\propto\Lambda^{0.3}`$ |

(40-point quadrature in $`\log r`$ over 32 units; the third value in each
row is the least accurate.) Integrated over the remaining variable with a hard cutoff these
would give $`\log^{k+1}`$ or a power of the cutoff, exceeding $`\log^2`$.

They are artefacts of cutting through the light cones. The integrand is a
distribution such as $`(x-i0)^{-1-p}`$ there; its integral is finite by
contour deformation, and removing a slab $`|x|<\delta`$ removes a piece of
the same size as what is kept. In an analytic regulator the same terms are
pure powers $`|c|^{-p}`$ with no logarithm, hence no pole unless the exponent
vanishes, and their derivatives at $`p=0`$ give at most a single pole.

So:

- the **edge statement** is regulator independent and unaffected;
- the **double pole** must be defined with an analytic regulator, as in
  section 5, not with a hard cutoff on $`x_{0j}^2`$.

The test `test_hard_cutoff_is_not_an_admissible_regulator_for_growing_weights`
records this behaviour.

*A uniform mass, by contrast* (`coulomb`, `tests/test_coulomb.py`).

**The regulator.** Give all four propagators the same mass $`M`$, and build
the weight from the massive invariants: $`\hat z^p`$, with
$`\hat x_{0i}^2=x_{0i}^2-M^2`$. For the weight $`z^p`$ this is the
four-dimensional box with powers $`(1+p,1-p,1+p,1-p)`$ and $`U^2M^2`$ added
to its second Symanzik polynomial. This is the one-loop Coulomb-branch
regulator of Alday, Henn, Plefka and Schuster (arXiv:0908.0684).

**The lemma.** Split $`(A+M^2)^{-2}`$ by a Mellin–Barnes integral in
$`M^2`$. With $`B(w)`$ the box above in $`D=4-2w`$ dimensions, normalised by
$`\Gamma(2+w)/\prod_i\Gamma(a_i)`$,

```math
I_M=\frac1{2\pi i}\int_{c-i\infty}^{c+i\infty}\Gamma(-w)\,(M^2)^w\,B(w)\,dw,\qquad -2<c<0,
```

on a line in the strip where the parametric integral of $`B`$ converges.
Write $`B(w)=P_{-2}/w^2+P_{-1}/w+P_0+\dots`$ and $`L=\log M^2`$. The poles
to the right are at $`w=0`$ (triple) and at the positive integers, so

```math
I_M=\tfrac12P_{-2}L^2+(P_{-1}+\gamma P_{-2})L+\big(P_0+\gamma P_{-1}+(\tfrac{\gamma^2}2+\tfrac{\pi^2}{12})P_{-2}\big)+O(M^2L^2).
```

- The coefficient of $`L^2`$ is half the double pole. For every $`p`$, the
  leading coefficient is the same functional, $`2M[z^p]`$ up to the factor
  $`st(s/t)^p`$.
- At $`p=0`$ this is $`2\log(M^2/{-s})\log(M^2/{-t})-\pi^2`$, the known
  one-loop result; the $`\gamma`$ terms cancel.
- This is the Mellin inverse of the remark that the extra dimensions of
  $`D=4+2\eta`$ act as an integrated mass. It is a check of the
  normalisation and of the scheme independence of the leading coefficient,
  not a new result.

**The check, set before it was run.**
- Prediction: $`|st(s/t)^pI_M-S(L)|\le50\,M^2L^2`$ for $`M^2\le10^{-4}`$, with
  $`S(L)`$ the three terms above.
- The Laurent coefficients come from the continued box of
  `lorentzian_edges`.
- $`I_M`$ is computed by direct quadrature. The $`u`$-integral is in closed
  form, $`A^{-s/2}C^{s/2-2}\Phi_s(\kappa)`$, with $`\Phi_s`$ a Chebyshev
  series on $`[0,1]`$; this is stable at the double root.

| $`p`$ | $`M^2=10^{-4}`$ | $`10^{-5}`$ | $`10^{-6}`$ | $`10^{-7}`$ |
| --- | --- | --- | --- | --- |
| $`10^{-4}`$ | 3.53 | 3.91 | 4.14 | 4.30 |
| $`0.2`$ | 3.69 | 4.07 | 4.29 | 4.44 |
| $`-0.3`$ | 2.65 | 2.93 | 3.09 | 3.21 |
| $`0.25+0.15i`$ | 3.79 | 4.18 | 4.41 | 4.56 |

The table gives $`|st(s/t)^pI_M-S(L)|/(M^2L^2)`$, at $`s=-1.0928`$,
$`t=-2.9072`$, with the quadrature converged to $`10^{-9}`$ relative. All 16
cases pass. At $`M^2=10^{-7}`$ the expansion matches to about $`2\times10^{-7}`$
relative.

**Scope.**
- This is one loop. At higher loops the Coulomb-branch regulator also gives
  masses to the outer propagators of the other loops. The function $`F`$ then
  depends on the mass.
- So the higher-loop statement needs an assumption: $`F_M\to F(\hat z)`$
  where $`x_{0i}^2\gg M^2`$, with an integrable majorant, and the region
  $`x_{0i}^2\lesssim M^2`$ contributes at most a single logarithm.
- That amounts to the regulator independence of $`\Gamma_{\rm cusp}`$. It is
  checked to three loops in the literature (Henn, Naculich, Schnitzer and
  Spradlin, arXiv:1001.1358), not proved.
- If $`F`$ is evaluated at the massless $`z`$ instead of $`\hat z`$, the lemma
  does not apply. That case is not computed here.

## 5. Item 2: dimensional regularisation

**Local density with the dimensional weight.** In $`D=4-2\epsilon`$ the
transverse measure becomes $`\rho^{-\epsilon}d\rho`$. For $`F=z^p`$ and
$`\epsilon>|\operatorname{Re}p|`$ the quadrant sum, rescaled by
$`|c_-c_+/D|^{\epsilon}`$, has a limit at the cusp. In the region
$`\rho\sim|c_-c_+/D|`$ one has $`z=-1+\rho|D|/(c_-c_+)`$, so each quadrant is
a ray integral of $`z^{p-1}|1+z|^{-\epsilon}`$ on its sheet, an Euler Beta
function. The sum is

```math
Q_\epsilon(p)=-2\cos(\pi p)\,\Gamma(p)\Big[e^{-i\pi p}\frac{\Gamma(\epsilon-p)}{\Gamma(\epsilon)}
-\frac{\Gamma(1-\epsilon)}{\Gamma(1+p-\epsilon)}\Big]
+2e^{-i\pi p}\frac{\Gamma(1-\epsilon)\Gamma(\epsilon-p)}{\Gamma(1-p)} .
```

The numerical quadrant sum with the $`\rho^{-\epsilon}`$ weight agrees with
this to $`2\times10^{-4}`$ at $`(p,\epsilon)=(-0.2,0.5)`$ and $`(-0.4,0.3)`$. The
closed form is meromorphic in $`\epsilon`$, and

```math
\lim_{\epsilon\to0}Q_\epsilon(p)=2\pi i\,\frac{\sin\pi p}{\pi p}=2\pi i\,M[z^p],
```

with error linear in $`\epsilon`$. This is the value of the unregulated
loop integral. The other regions ($`\rho\sim|c_\pm|`$) scale as pure powers
of $`|c_\mp|`$ for $`p\ne0`$ and give no double pole.

This is the method of regions. It is consistent with, and explains, the
global Mellin–Barnes evaluation of
[GATE_6_FUNCTIONAL.md](GATE_6_FUNCTIONAL.md), which gives
$`L[z^p]=\sin\pi p/(\pi p)`$ for the whole integral. It is not an independent
proof: the domains of convergence of the two steps ($`\epsilon>|{\rm Re}\,p|`$
for the rays, $`\epsilon<0`$ for the collinear integrals) do not overlap,
and the continuation between them is the standard dimensional-regularisation
argument.

**Lemma 3 (from the Mellin family to a class of weights).** Suppose
$`f(L)=F(e^L)`$ is holomorphic for $`|\operatorname{Im}L|<W`$ with
$`|f(L)|\le A(1+|L|)^k`$ there. Fix an integer $`m`$ with $`m\pi\ge W`$.
Then for every $`0<\sigma<1/m`$ and every $`L`$ in the strip,

```math
f(L)=\int_{\operatorname{Re}p=-\sigma}c_+(p)\,e^{pL}\,dp+\int_{\operatorname{Re}p=\sigma}c_-(p)\,e^{pL}\,dp .
```

$`c_+`$ is holomorphic for $`-1/m<\operatorname{Re}p<0`$ and $`c_-`$ for
$`0<\operatorname{Re}p<1/m`$, and for every $`\delta'>0`$

```math
|c_\pm(\sigma'+i\tau)|\le C(\sigma',\delta')\,e^{-(W-\delta')|\tau|},
```

with $`C`$ bounded on compact subsets of the open strips.

*Proof.* Let $`\chi(L)=1/(1+e^{L/m})`$, whose poles lie at
$`\operatorname{Im}L=\pm m\pi,\pm3m\pi,\dots`$, outside the strip. Put
$`f_+=f\chi`$ and $`f_-=f(1-\chi)`$. On
$`|\operatorname{Im}L|\le W-\delta'`$,
$`|f_+(L)|\le A'(1+|L|)^k\min(1,e^{-\operatorname{Re}L/m})`$. So

```math
c_+(p)=\frac{1}{2\pi i}\int_{\mathbb R}f_+(L)\,e^{-pL}\,dL
```

converges absolutely for $`-1/m<\operatorname{Re}p<0`$ and is holomorphic
there. Moving the line of integration to
$`\operatorname{Im}L=-\operatorname{sign}(\tau)(W-\delta')`$, which Cauchy's
theorem allows because the integrand decays at both ends, multiplies the
bound by $`e^{-(W-\delta')|\tau|}`$. The function $`f_+(L)e^{\sigma L}`$ is
smooth and integrable on the real line and its Fourier transform is
integrable, so Fourier inversion gives $`f_+(L)=\int c_+(p)e^{pL}dp`$ for
real $`L`$. Both sides are holomorphic for $`|\operatorname{Im}L|<W`$, the
right side by the decay of $`c_+`$, so they agree on the strip. The same
holds for $`f_-`$ with the signs reversed. $`\blacksquare`$

The constant $`C(\sigma',\delta')`$ grows like $`|\sigma'|^{-(k+1)}`$ as
$`\sigma'\to0`$, because $`f`$ does not decay.

**The hypothesis for the three weights.** $`\bar F^{(0)}`$ and
$`\bar F^{(1)}`$ are polynomials in $`L`$: the hypothesis holds for every
$`W`$. $`\bar F^{(2)}`$ is holomorphic for $`|\operatorname{Im}L|<3\pi`$
(section 2) but unbounded near $`L=\pm3\pi i`$, so take
$`W=3\pi-\delta`$ with $`\delta`$ small (below, $`\delta+\delta'<0.3`$ is
needed, and $`m=3`$ works). On that strip it satisfies the bound with
$`k=4`$:

**Lemma 3′ (growth of the two-loop weight).** For every $`\delta>0`$ there
is $`C`$ with $`|\bar F^{(2)}(e^L)|\le C(1+|L|)^4`$ on
$`|\operatorname{Im}L|\le3\pi-\delta`$.

*Proof.* $`\bar F^{(2)}`$ is a polynomial in $`L`$,
$`A_n=\mathrm{Li}_n(a)`$ and $`B_n=\mathrm{Li}_n(b)`$, $`n=2,3,4`$, with
$`a=1/(1+z)`$, $`b=z/(1+z)=1-a`$, in which every term has total degree at
most 4 when $`L`$ counts 1 and $`A_n,B_n`$ count $`n`$. Its continuation is
the same polynomial in the continuations of $`A_n`$ and $`B_n`$.

On $`\operatorname{Re}L\ge1`$, $`|a|\le1/(e-1)<0.59`$. That region of the
strip is simply connected and meets the principal sheet, so there
$`A_n`$ is the power series of $`\mathrm{Li}_n`$ and
$`|A_n|\le\mathrm{Li}_n(0.59)`$. The point $`b`$ stays in the disc
$`|b-1|<0.59`$ and may wind around $`b=1`$, at most once in each direction in the strip. Each
turn adds $`\mp2\pi i\log^{n-1}(b)/(n-1)!`$ to $`\mathrm{Li}_n(b)`$, and
$`|\log b|\le0.9`$ on that disc, while $`\mathrm{Li}_n`$ with $`n\ge2`$ is
bounded on bounded sets. So $`A_n`$ and $`B_n`$ are bounded and
$`|\bar F^{(2)}|\le C(1+|L|)^4`$.

On $`\operatorname{Re}L\le-1`$ the same holds with $`a`$ and $`b`$
exchanged, since $`z\to1/z`$ exchanges them.

The set $`|\operatorname{Re}L|\le1`$, $`|\operatorname{Im}L|\le3\pi-\delta`$
is compact and $`\bar F^{(2)}(e^L)`$ is holomorphic on a neighbourhood of
it (section 2), so it is bounded there. $`\blacksquare`$

The same two statements, holomorphy on $`|\operatorname{Im}L|<3\pi`$ and
polynomial growth (with $`k=6`$), are proved for the published
three-loop weight in [THREE_LOOP_WEIGHT.md](THREE_LOOP_WEIGHT.md), by an
exact expansion at $`z=-1`$ that also gives a second proof of section 2
for $`\bar F^{(2)}`$.

The test `test_two_loop_weight_is_polynomially_bounded_on_the_cover` finds
$`|\bar F^{(2)}|/(1+|L|)^4\le130`$ for $`|\operatorname{Im}L|\le2.9\pi`$,
$`|\operatorname{Re}L|\le40`$.

**Correction.** An earlier version stated this lemma on lines
$`0<\sigma<1`$ with $`W=2\pi+\delta`$. With the cutoff function used the
strips have width $`1/m`$ ($`1/4`$ or $`1/3`$), not 1. More importantly the lines must lie in
$`|\operatorname{Re}p|<\eta`$ for the exchange of integrals below, which the
earlier version did not require.

**Lemma 4 (uniform bound).** Let
$`N_\eta(p)=\epsilon^2st\times`$(regulated integral of $`z^p`$) at
$`\epsilon=-\eta`$. For $`|\operatorname{Re}p|\le\sigma_0<1`$ and
$`0<\eta\le\eta_0`$ with $`\sigma_0+\eta_0<1`$,

```math
|N_\eta(\sigma+i\tau)|\le C\,\frac{e^{\pi|\tau|}}{1+|\tau|},
```

with $`C`$ independent of $`\eta`$ and $`\tau`$.

*Proof.* On the contour $`w=-1-p+\eta/2+iy`$ of the Mellin–Barnes integral
two of the Gamma functions lose their dependence on $`p`$:

```math
N_\eta(p)=\frac{\eta^2}{\Gamma(2\eta)}\int\frac{dy}{2\pi}\,
\big|\Gamma(\tfrac\eta2+iy)\big|^4\Big(\frac st\Big)^{\eta/2+iy}\,
\frac{\Gamma(1+p-\tfrac\eta2-iy)\,\Gamma(1-p-\tfrac\eta2+iy)}
{\Gamma(1+p)^2\,\Gamma(1-p)^2}.
```

By Stirling's bound on vertical strips the numerator is at most
$`C_1(1+|\tau-y|)\,e^{-\pi|\tau-y|}`$, and
$`|\Gamma(1+p)\Gamma(1-p)|^{-2}=|\sin\pi p/(\pi p)|^2\le C_2e^{2\pi|\tau|}/(1+\tau^2)`$.
Since $`e^{-\pi|\tau-y|}\le e^{-\pi|\tau|}e^{\pi|y|}`$, the ratio is at most
$`C_3e^{\pi|\tau|}e^{\pi|y|}(1+|y|)/(1+|\tau|)`$, using
$`1+|\tau-y|\le(1+|\tau|)(1+|y|)`$. The weight satisfies
$`|\Gamma(\eta/2+iy)|^4\le C_4e^{-2\pi|y|}(1+|y|)^{2+2\eta}(\eta^2/4+y^2)^{-2}`$
(it behaves as $`(\eta^2/4+y^2)^{-2}`$ near $`y=0`$ and as
$`4\pi^2|y|^{2\eta-2}e^{-2\pi|y|}`$ for large $`|y|`$), so its integral
against $`e^{\pi|y|}(1+|y|)`$ is at most $`C_5/\eta^3`$. With
$`\eta^2/\Gamma(2\eta)\le3\eta^3`$ the factors of $`\eta`$ cancel.
$`\blacksquare`$

**Timelike diagonal.** For $`s/t<0`$ the factor $`(s/t)^{iy}`$ has modulus
up to $`e^{\pi|y|}`$ and the step
$`e^{-\pi|\tau-y|}\le e^{-\pi|\tau|}e^{\pi|y|}`$ above loses the decay in
$`y`$. Use instead the bounds of
[GATE_6_CONTOUR.md](GATE_6_CONTOUR.md) section 7. The integrand is at most

```math
C\,\frac{(1+|y|)^6\,(1+|\tau-y|)^5}{(\eta^2/4+y^2)^2}\;e^{-\pi|y|-\pi|\tau-y|} .
```

By the triangle inequality $`e^{-\pi|y|-\pi|\tau-y|}=e^{-\pi|\tau|}e^{-2\pi d(y)}`$,
where $`d(y)`$ is the distance from $`y`$ to the interval between $`0`$ and
$`\tau`$. For $`|y|\le1`$ the integral is at most
$`C(1+|\tau|)^5e^{-\pi|\tau|}/\eta^3`$. For $`|y|\ge1`$ the denominator is at
least 1 and the integral is at most $`C(1+|\tau|)^{12}e^{-\pi|\tau|}`$: the
interval has length $`|\tau|`$ and the two tails converge. With
$`\eta^2/\Gamma(2\eta)\le2.3\,\eta^3`$ and
$`|\sin\pi p/(\pi p)|^2\le Ce^{2\pi|\tau|}`$,

```math
|N_\eta(\sigma+i\tau)|\le C\,(1+|\tau|)^{12}\,e^{\pi|\tau|}\qquad(s/t<0),
```

uniformly in $`\eta`$. The power of $`|\tau|`$ does not matter below. The
test `test_uniform_bound_at_a_timelike_diagonal` finds
$`|N_\eta|(1+\tau)e^{-\pi\tau}`$ between 0.56 and 3.6 at
$`\arg(s/t)=\pi`$.

The test evaluates $`|N_\eta(\sigma+i\tau)|(1+\tau)e^{-\pi\tau}`$ for
$`\tau`$ up to 8 and $`\eta=0.1,0.02,0.004`$: it stays between 0.57 and 3.6.
It also checks $`N_\eta(p)\to4\sin\pi p/(\pi p)`$ at a complex $`p`$.

**Conclusion of item 2.** Let $`\Phi`$ be the largest value of
$`|\arg z|`$ on the integration contour of
[GATE_6_CONTOUR.md](GATE_6_CONTOUR.md), and suppose $`W>\Phi`$. Choose
$`\delta'<W-\Phi`$ and $`m`$ as in Lemma 3. Write $`I_\eta[F]`$ for the
regulated integral with weight $`F`$ on that contour, with the measure
$`d^Dx_0/(-i\pi^{D/2})`$ and in units $`|t|=1`$. (With the plain measure,
Proposition 8 gives
$`\epsilon^2st\int z^p/\prod x_{0i}^2=-i\pi^{2+\eta}(-t+i0)^{\eta}N_\eta(p;s/t)`$,
where $`(-t+i0)^\eta=|t|^\eta`$ for $`t<0`$ and $`|t|^\eta e^{i\pi\eta}`$ for
$`t>0`$, and $`s/t`$ carries the $`-i0`$ of both diagonals: its argument is
$`0`$ for spacelike diagonals, $`\pi`$ for $`s>0`$ and $`-\pi`$ for $`t>0`$.)

*Step A (exchange of integrals).* Fix $`0<\eta<\tfrac12`$ and take
$`\sigma=\tfrac12\min(\eta,1/m)`$. On the contour
$`|z^p|\le|z|^{\operatorname{Re}p}e^{\Phi|\tau|}`$, and the regulated
integrand with weight $`|z|^{\pm\sigma}`$ is absolutely integrable because
$`\sigma<\eta`$ (GATE_6_CONTOUR, Lemma 8′). With
$`|c_\pm|\le Ce^{-(W-\delta')|\tau|}`$ the double integral over the contour
and over $`p`$ converges absolutely, so by Fubini

```math
I_\eta[F]=\int_{\operatorname{Re}p=-\sigma}c_+(p)\,I_\eta[z^p]\,dp+\int_{\operatorname{Re}p=\sigma}c_-(p)\,I_\eta[z^p]\,dp .
```

The condition $`\sigma<\eta`$ is necessary: for $`|\operatorname{Re}p|\ge\eta`$
the integral of $`|z^p|`$ over the contour diverges near the cusps.

*Step B (each power).* For $`|\operatorname{Re}p|<\eta`$,
$`\epsilon^2st\,I_\eta[z^p]=u_\eta N_\eta(p;s/t)`$, the Mellin–Barnes form
(GATE_6_CONTOUR, Proposition 8 and Lemmas 13 and 14), with $`u_\eta=1`$
for $`t<0`$ and $`u_\eta=e^{i\pi\eta}`$ for $`t>0`$. The factor $`u_\eta`$ is
entire, of modulus one and equal to 1 at $`\eta=0`$, so steps C and D and
Theorem M are unchanged by it, and it is not written below. (An earlier
version omitted it, and gave the argument of $`s/t`$ as $`+\pi`$ in both
timelike regions. For $`t>0`$ that expression, $`N_\eta(p;|x|e^{i\pi})`$,
agrees with the correct one through the single pole and differs from it at
order $`\eta^2`$: the difference is
$`-i\pi\eta^2\,\tfrac12N_0(p)\,[\log|x|+\pi\cot\pi p-1/p]+O(\eta^3)`$,
which is $`-2\pi i\,\eta^2\log|s/t|`$ at $`p=0`$. So the double and the
single pole were right and the finite part was not. The two corrections
belong together: with the argument $`-\pi`$ and without the phase, the
absorptive part of the single pole would have the wrong sign. A review
found this.)

*Step C (moving the lines).* For fixed $`\eta`$, $`N_\eta(p)`$ is
holomorphic for $`|\operatorname{Re}p|<1-\eta`$ (Lemma 13; its straight
line in fact serves for $`|\operatorname{Re}p|<1-\eta/2`$) and bounded there
by Lemma 4. So $`c_\pm(p)N_\eta(p)`$ is holomorphic between
$`\operatorname{Re}p=\mp\sigma`$ and $`\operatorname{Re}p=\mp\sigma_0`$,
$`\sigma_0=1/(2m)`$, and is at most $`C(1+|\tau|)^{12}e^{-(W-\delta'-\pi)|\tau|}`$
there. Since $`W-\delta'>\pi`$, Cauchy's theorem moves both lines to
$`\operatorname{Re}p=\mp\sigma_0`$, which do not depend on $`\eta`$.

*Step D (the limit).* On the fixed lines $`c_\pm N_\eta`$ is dominated
uniformly in $`\eta`$ by an integrable function, and
$`N_\eta(p)\to4\sin\pi p/(\pi p)`$. By dominated convergence

```math
\lim_{\eta\to0}\epsilon^2st\,I_\eta[F]=\int c(p)\,\frac{4\sin\pi p}{\pi p}\,dp=4\,M[F],
```

the last step being Lemma 3 on the unit circle and
$`M[z^p]=\sin\pi p/(\pi p)`$. So the double pole of the regulated integral
with weight $`F`$ is $`4M[F]`$.

**Which cases this covers.** By GATE_6_CONTOUR section 5:

| Region | Bound on $`\Phi`$ proved | $`\Phi`$ measured |
| --- | --- | --- |
| $`(-,-)`$ | $`2\pi+4e`$, with $`e<0.2`$ required by (D) and $`e\le0.108`$ at the contours evaluated | $`2\pi`$ |
| $`(+,-)`$, $`(-,+)`$ | $`2\pi+0.1908`$ (GATE_6_PHASE); $`3\pi-0.3`$ by Lemma Q alone | $`2\pi`$ on the contours surveyed |

- $`\bar F^{(0)}`$ and $`\bar F^{(1)}`$: any $`W`$ is allowed.
- $`\bar F^{(2)}`$: $`W=3\pi-\delta`$ (section 2 and Lemma 3′), which exceeds
  $`\Phi`$ in every region.

So the conclusion holds for all three weights at every square for which the
certificate of GATE_6_CONTOUR passes. The certificate is verified in
interval arithmetic for every square with
$`2.5\times10^{-15}\le s/t\le4\times10^{14}`$ in the region $`(-,-)`$,
$`1\le|s/t|\le4\times10^{14}`$ in $`(+,-)`$ and
$`2.5\times10^{-15}\le|s/t|\le1`$ in $`(-,+)`$ (GATE_6_CONTOUR section 9;
the ranges were $`0.00076`$ to $`1341`$ and $`1.0001`$ to $`1342`$ before a
graded cover extended them), and by GATE_6_PHASE section 7.1, with
constants scaled with the square, for every square: every $`s/t>0`$ in
$`(-,-)`$ and every square with a timelike diagonal. So the conclusion holds
at every light-like square. The constants of the contour, and with them
the quantitative estimates on the contour, degenerate as the square does;
the conclusion does not: Theorem U below makes it uniform in the square,
with a remainder that grows only like $`\log|s/t|`$.

**What "double pole" means.** The statement proved is the limit of
$`\epsilon^2st\,I_\eta[F]`$ as $`\eta\to0`$. For spacelike diagonals there is
also a rate. By the corollary of
[CUSP_LOCAL_MODEL.md](CUSP_LOCAL_MODEL.md),
$`|N_\eta(p)-4\sin\pi p/(\pi p)|\le C\eta(1+|\tau|)e^{2\pi|\tau|}`$ on the
fixed lines, and $`|c(p)|\le Ce^{-(W-\delta')|\tau|}`$ with
$`W-\delta'>2\pi`$, so

```math
I_\eta[F]=\frac{4\,M[F]}{\eta^2\,st}+O\Big(\frac1\eta\Big)\qquad(s,t<0).
```

Here $`\delta'`$ must be chosen with $`W-\delta'>2\pi`$. The corollary has
been checked by an independent review. Meromorphy in $`\eta`$ is
Theorem M below. With a timelike diagonal the same rate holds, by section 6 of
CUSP_LOCAL_MODEL, with $`W-\delta'>2\pi+\gamma'`$; that section and the
exact formula of its section 7 have been checked by an independent review.
Theorem U below supersedes both statements: in all three regions
$`I_\eta[F]=4M[F]/(\eta^2st)+O\big((1+|\log|s/t||)/\eta\big)`$ with a
constant independent of the square, and with no condition beyond
$`W>\Phi`$.

**Theorem M (meromorphy in $`\eta`$).** Let $`F`$ satisfy the hypothesis
of Lemma 3 with $`W>\Phi`$ and $`W>\pi`$, at a square where steps A to C
apply, and let $`\sigma_0=1/(2m)`$. Then $`\epsilon^2st\,I_\eta[F]`$,
defined for small $`\eta>0`$ by the integral over the contour, is the
restriction of a function analytic in the region

```math
\Omega=\{-\tfrac12<\operatorname{Re}\eta<\tfrac12-\sigma_0\}.
```

So $`I_\eta[F]`$ continues meromorphically to $`\Omega`$. Its only
singularity there is at $`\eta=0`$, a pole of order at most two with
coefficient $`4M[F]/(st)`$. This holds for the three benchmark weights in
all three regions.

*Proof.* (i) *Continuation of the box.* Write $`\zeta=\eta/2+iy`$ in the
formula of Lemma 4, so that
$`|\Gamma(\eta/2+iy)|^4=\Gamma(\zeta)^2\Gamma(\eta-\zeta)^2`$:

```math
N_\eta(p)=\frac{\eta^2}{\Gamma(2\eta)\Gamma(1+p)^2\Gamma(1-p)^2}\int_{\operatorname{Re}\zeta=\eta/2}\frac{d\zeta}{2\pi i}\,G(\zeta),\qquad
G=\Gamma(\zeta)^2\Gamma(\eta-\zeta)^2\Big(\frac st\Big)^{\zeta}\Gamma(1+p-\zeta)\Gamma(1-p-\eta+\zeta).
```

Take $`0<\eta<\tfrac12-\sigma_0`$ and $`|\operatorname{Re}p|\le\sigma_0`$.
Between $`\operatorname{Re}\zeta=-\tfrac12`$ and
$`\operatorname{Re}\zeta=\eta/2`$ the only pole of $`G`$ is the double pole
of $`\Gamma(\zeta)^2`$ at $`\zeta=0`$: the poles of
$`\Gamma(1-p-\eta+\zeta)`$ have
$`\operatorname{Re}\zeta\le\operatorname{Re}p+\eta-1<-\tfrac12`$ and the
others lie to the right. $`G`$ decays exponentially in $`y`$, so the line
can be moved:

```math
N_\eta(p)=\frac{\eta^2}{\Gamma(2\eta)\Gamma(1+p)^2\Gamma(1-p)^2}\,\big(R+J\big),\qquad
J=\int_{\operatorname{Re}\zeta=-1/2}\frac{d\zeta}{2\pi i}\,G(\zeta),
```

```math
R=\Gamma(\eta)^2\,\Gamma(1+p)\,\Gamma(1-p-\eta)\Big[\log\frac st-2\psi(\eta)-2\gamma_E-\psi(1+p)+\psi(1-p-\eta)\Big].
```

$`R`$ is the residue at $`\zeta=0`$: $`\Gamma(\zeta)^2=\zeta^{-2}-2\gamma_E\zeta^{-1}+\dots`$,
and the bracket is $`-2\gamma_E`$ plus the logarithmic derivative of the
other factors. For complex $`\eta\in\Omega`$ the poles of the integrand of
$`J`$ stay off the line ($`\operatorname{Re}\eta+\tfrac12>0`$ and
$`\tfrac12-\operatorname{Re}p-\operatorname{Re}\eta>0`$), so $`J`$ is
analytic in $`\eta`$ on $`\Omega`$. $`R`$ is analytic on $`\Omega`$ except
for a triple pole at $`\eta=0`$, which the triple zero of
$`\eta^2/\Gamma(2\eta)`$ cancels. So the right side defines $`N_\eta(p)`$
as an analytic function of $`\eta\in\Omega`$, for every $`p`$ with
$`|\operatorname{Re}p|\le\sigma_0`$, and it is analytic in $`p`$ there. At
$`\eta=0`$ it equals $`4\sin\pi p/(\pi p)`$: $`\eta^2\Gamma(\eta)^2/\Gamma(2\eta)\cdot(-2\psi(\eta))\to4`$
and the term with $`J`$ vanishes.

(ii) *Bound.* For $`\eta`$ in a compact subset $`K`$ of
$`\Omega\setminus\{0\}`$ and $`p=\sigma+i\tau`$, $`|\sigma|\le\sigma_0`$:
on $`\operatorname{Re}\zeta=-\tfrac12`$, by Stirling's bound,
$`|\Gamma(\zeta)^2\Gamma(\eta-\zeta)^2|\le C(1+|y|)^ae^{-2\pi|y|}`$,
$`|(s/t)^\zeta|\le Ce^{\pi|y|}`$ (the case of a timelike diagonal,
$`\arg(s/t)=\pm\pi`$, included) and
$`|\Gamma(1+p-\zeta)\Gamma(1-p-\eta+\zeta)|\le C(1+|\tau-y|)^{a}e^{-\pi|\tau-y|}`$.
As in Lemma 4, $`e^{-\pi|y|-\pi|\tau-y|}\le e^{-\pi|\tau|}`$ with exponential
decay away from the interval between 0 and $`\tau`$, so
$`|J|\le C(1+|\tau|)^{a'}e^{-\pi|\tau|}`$. Also
$`|R|\le C(1+|\tau|)^{a'}e^{-\pi|\tau|}`$, and
$`|\Gamma(1+p)\Gamma(1-p)|^{-2}\le Ce^{2\pi|\tau|}`$. Hence

```math
|N_\eta(p)|\le C_K\,(1+|\tau|)^{a'}\,e^{\pi|\tau|}.
```

The same bound holds on a disc about $`\eta=0`$ by the maximum principle,
applied in $`\eta`$ at fixed $`p`$ on a circle $`|\eta|=r`$.

(iii) *The weight.* By steps A to C, for real $`0<\eta<\eta_0`$,

```math
\epsilon^2st\,I_\eta[F]=\int_{\operatorname{Re}p=-\sigma_0}c_+(p)\,N_\eta(p)\,dp+\int_{\operatorname{Re}p=\sigma_0}c_-(p)\,N_\eta(p)\,dp .
```

By (ii) and $`|c_\pm|\le Ce^{-(W-\delta')|\tau|}`$ with $`W-\delta'>\pi`$,
the right side converges uniformly for $`\eta`$ in compact subsets of
$`\Omega`$, and the integrand is analytic in $`\eta`$. So the right side is
analytic on $`\Omega`$. Its value at $`\eta=0`$ is $`4M[F]`$ by step D.
$`\blacksquare`$

The theorem has the same conditions as steps A to D: the contour and its
certificate, Proposition 8 and Lemma 14. `box_continued` evaluates the
formula of (i). It agrees with the Mellin–Barnes form to $`10^{-21}`$ at
five points, two of them with a timelike diagonal; it is continuous
through $`\eta=0`$ ($`3.74236`$ at $`\eta=10^{-4}`$, $`3.74155`$ at
$`-10^{-4}`$, against $`4\sin\pi p/(\pi p)=3.74196`$ at $`p=0.2`$,
$`s/t=2.5`$); and
$`|N_\eta|(1+\tau)e^{-\pi\tau}`$ stays between 0.7 and 1 for
$`\tau=2,4,8`$ at $`\eta=-0.2`$ and $`\eta=0.15i`$. "Coefficient" means
the coefficient of $`\eta^{-2}`$; the order is exactly two unless
$`M[F]=0`$. An independent review checked every step: it confirmed the
residue against a numerical small-circle residue to 12 digits, compared
`box_continued` with its own quadrature at five points with $`\eta>0`$
and, on a different contour, at six points with $`\eta`$ negative or
complex (differences below $`10^{-22}`$), and found equal one-sided
derivatives at $`\eta=0`$.

The two direct parameter quadratures, `parametric_double_pole` and
`parametric_double_pole_rotated`, were not checks near $`\eta=0`$ in
their first form. Their ranges in the logarithmic variables were fixed,
while the double pole comes from tails of length $`1/\eta`$, and below
$`\eta\approx0.01`$ (spacelike) and $`\eta\approx0.1`$ (timelike, rotated)
they returned a wrong number without warning. They are now arranged so
that those tails are done in closed form (`_parametric_box`): the inner
integral over $`y`$ is 1 below a window and a pure exponential above it,
its two asymptotic forms in $`q`$ are exact to rounding, and beyond
$`x=e^{-A_0}`$ the integrand is $`e^{-\eta a}(a\,m_0+m_1)`$ with
$`m_0=S^{-1-p}B(1+p,1-p-\eta)`$. Relative difference from
`box_continued` at $`p=0.2`$, $`|s/t|=2.5`$:

| $`\eta`$ | 0.25 | 0.1 | 0.03 | 0.01 | 0.003 | $`10^{-3}`$ | $`10^{-5}`$ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Spacelike, before | $`2\times10^{-10}`$ | $`10^{-8}`$ | $`2\times10^{-7}`$ | $`8\times10^{-7}`$ | 0.96 | 0.99 | 1.00 ($`10^{-4}`$) |
| Timelike, before | $`7\times10^{-10}`$ | $`2\times10^{-5}`$ | 0.60 | 0.90 | 0.99 | 1.00 | 1.00 ($`10^{-4}`$) |
| Spacelike, now | $`2\times10^{-12}`$ | $`4\times10^{-12}`$ | $`2\times10^{-13}`$ | $`8\times10^{-15}`$ | | $`3\times10^{-15}`$ | $`10^{-15}`$ |
| Timelike, now | $`10^{-10}`$ | $`10^{-11}`$ | $`4\times10^{-13}`$ | $`2\times10^{-14}`$ | | $`2\times10^{-15}`$ | $`10^{-15}`$ |

The agreement at small $`\eta`$ is that good because the leading terms
are then the closed-form tails; the numerical part enters at relative
order $`\eta`$. So the Feynman-parameter form, the Mellin–Barnes form and
the continued form now agree down to $`\eta\to0`$, where all tend to
$`4\sin\pi p/(\pi p)`$. None of the earlier results near $`\eta=0`$
depended on the two quadratures; the tests that used them ran at
$`\eta\ge0.25`$.

An independent review checked the reduction, the window, the asymptotic
forms, $`m_0`$, $`m_1`$ and the normalisation by hand, and compared with
its own Mellin–Barnes evaluation and with a brute-force nested
quadrature that uses none of the closed forms ($`7\times10^{-12}`$ between
those two). It reproduced the table, and found that the first rewrite
still failed at the ends of the range of $`p`$: for $`p`$ within 0.02 of
$`-1`$ it returned a wrong value (relative error up to $`4\times10^{-3}`$)
with only a library warning, for $`1-p-\eta\le0.1`$ it did not finish,
and a rotation in the wrong direction gave a wrong value silently. The
cause was the same as before, ranges of length $`1/(1+p)`$ and
$`1/(1-p-\eta)`$. These are now closed forms too (below
$`|Sw|=e^{-80}`$, and above $`|Sw|=e^{40}`$ in the two regimes of $`h`$),
the integrand is evaluated in logarithmic form, and the function checks
its arguments and its own error estimates, raising an error instead of
returning a doubtful number. Against the Mellin–Barnes form:

| $`(p,\eta)`$, spacelike unless noted | Relative difference |
| --- | --- |
| $`(-0.99,0.05)`$, $`(-0.98,0.1)`$ | $`5\times10^{-15}`$, $`8\times10^{-14}`$ |
| $`(-0.995,0.3)`$ timelike, $`\vert s/t\vert=0.4`$ | $`10^{-13}`$ |
| $`(0.9,0.05)`$, and timelike | $`2\times10^{-13}`$, $`4\times10^{-13}`$ |
| $`(0.99,0.005)`$ | $`10^{-15}`$ |
| $`(0.5,0.49)`$, $`(0,0.9)`$, $`(0,0.99)`$ | $`2\times10^{-10}`$, $`8\times10^{-10}`$, $`5\times10^{-10}`$ |
| $`(0.6,10^{-8})`$; $`(0.2,10^{-10})`$ timelike | $`7\times10^{-16}`$; $`4\times10^{-16}`$ in the modulus (the imaginary part, $`6\times10^{-10}`$, to $`10^{-7}`$ of itself) |
| $`(0.95,0.04)`$ timelike, $`\vert s/t\vert=10^3`$, rotation 1.2 | $`2\times10^{-14}`$ |

Refused: $`\eta<10^{-12}`$; $`1-p-\eta<10^{-5}`$; a rotation that is
negative or brings the ray within 0.1 of the zero of $`1+Sw`$ (in
particular no rotation at all with a timelike diagonal). The error is
absolute, so a component much smaller than the modulus has fewer correct
digits. The same review then went through this second version: the
closed forms and the acceptance rule by hand, and about 160 cases
against its own reference ($`\eta`$ from $`10^{-12}`$ to 0.99, $`p`$ to
within $`10^{-6}`$ of $`\pm1`$, $`1-p-\eta`$ down to $`10^{-5}`$,
$`|s/t|`$ from $`10^{-12}`$ to $`10^{12}`$, all angles and rotations). No
wrong value; the largest error is $`8\times10^{-9}`$, and at most
$`10^{-10}`$ for $`\eta\le0.25`$. It is slow (minutes) on the rotated ray
when $`1-p-\eta\le0.01`$ or $`\eta\ge0.8`$.

A consequence is that the coefficient of the single pole is also a linear
functional of the weight, obtained from
$`\int c(p)\,\partial_\eta N_\eta(p)|_{\eta=0}\,dp`$. Its value depends on
conventions that do not affect the double pole: the form of Lemma 4 is in
units $`|t|=1`$ with the measure $`d^Dx_0/(-i\pi^{D/2})`$, the sign that
goes with the prescription $`x^2-i0`$ used here (the measure
$`d^Dx_0/(i\pi^{D/2})`$ of GATE_6_FUNCTIONAL goes with $`x^2+i0`$; an
earlier version of this sentence had that sign, which with $`x^2-i0`$
would give $`-4M[F]`$), and other choices
multiply $`N_\eta`$ by an entire non-vanishing function of $`\eta`$, which
shifts the single pole by a multiple of $`M[F]`$.

**Corollary M′ (through first order in $`\eta`$).** In the conventions
of Lemma 4, at a square where Theorem M applies:

(a) For $`|\operatorname{Re}p|\le\sigma_0`$ and small $`|\eta|`$, with
$`R`$ the residue of the proof above,

```math
N_\eta(p)=\frac{\eta^2R}{\Gamma(2\eta)\Gamma(1+p)^2\Gamma(1-p)^2}+O(\eta^3)
=\frac{\sin\pi p}{\pi p}\Big[4+2\eta\Big(\log\frac st-\psi(1+p)-\psi(1-p)\Big)\Big]+O(\eta^2).
```

Equivalently
$`N_\eta(p)=2(s/t)^\eta/(\Gamma(1+p)\Gamma(1+\eta-p))+2/(\Gamma(1-p)\Gamma(1+\eta+p))+O(\eta^2)`$.

(b) For $`F`$ as in Theorem M,

```math
\epsilon^2st\,I_\eta[F]=4M[F]+2\eta\Big[\Big(\log\frac st+2\gamma_E\Big)M[F]+M_{\log}[F]\Big]+O(\eta^2),\qquad
M_{\log}[F]=\frac1{2\pi}\int_{-\pi}^{\pi}F(e^{i\phi})\,\log(2+2\cos\phi)\,d\phi .
```

With a timelike diagonal $`\log(s/t)`$ is $`\log|s/t|+i\pi`$ in both
regions; for $`t>0`$ the factor $`e^{i\pi\eta}`$ of step B is included.
The constants in $`O(\cdot)`$ depend on the square.

*Proof.* (a) In (i) of the proof of Theorem M, $`J`$ is analytic at
$`\eta=0`$ and $`\eta^2/\Gamma(2\eta)=2\eta^3(1+O(\eta))`$, so the term
with $`J`$ is $`O(\eta^3)`$, at most
$`C|\eta|^3(1+|\tau|)^{a'}e^{\pi|\tau|}`$ by (ii). In the term with
$`R`$, $`\eta^2\Gamma(\eta)^2/\Gamma(2\eta)=2\eta(1+O(\eta^2))`$ and
$`-2\psi(\eta)-2\gamma_E=2/\eta+O(\eta)`$, so it is
$`\Gamma(1-p-\eta)/(\Gamma(1+p)\Gamma(1-p)^2)`$ times
$`4+2\eta(\log(s/t)-\psi(1+p)+\psi(1-p))+O(\eta^2)`$, and
$`\Gamma(1-p-\eta)/\Gamma(1-p)=1-\eta\psi(1-p)+O(\eta^2)`$. The
remainders grow at most like a power of $`\log(2+|\tau|)`$ times
$`e^{\pi|\tau|}`$. The second form has the same expansion. (b) Integrate
(a) against $`c_\pm(p)`$ as in (iii). $`\int c_\pm(p)\frac{\sin\pi p}{\pi p}dp=M[F]`$,
and since

```math
\frac1{2\pi}\int_{-\pi}^{\pi}e^{ip\phi}\log(2+2\cos\phi)\,d\phi=-\frac{\sin\pi p}{\pi p}\,\big(2\gamma_E+\psi(1+p)+\psi(1-p)\big),
```

the term with the digamma functions is $`2\gamma_EM[F]+M_{\log}[F]`$. For
$`t>0`$, $`e^{i\pi\eta}\cdot4M[F]`$ adds $`4i\pi\eta M[F]`$, which turns
$`\log|s/t|-i\pi`$ into $`\log|s/t|+i\pi`$. $`\blacksquare`$

The two terms of the second form in (a) are the two edge pieces of
CUSP_LOCAL_MODEL section 11.5, each with its double and its single
pole: the single pole of the regulated integral is the sum of those of
its two edge pieces, and neither has one beyond that of the regulated
circle functional. That statement is proved there from the
one-dimensional form of an edge piece, without the Mellin–Barnes
integral, so the two derivations check each other.

Numerically, at five points, one with complex $`p`$ and one with a
timelike diagonal: `box_residue_form` differs from the Mellin–Barnes
form by between $`5\eta^3`$ and $`18\eta^3`$ in modulus, and
`box_two_edge_pieces` by between $`5\eta^2`$ and $`13\eta^2`$. For $`F=\log^2z+\pi^2`$,
$`M[F]=6.5797`$ and $`M_{\log}[F]=4.8082`$, and the difference between
the regulated integral and the first-order formula of (b), divided by
$`\eta^2`$, is $`-94.1`$, $`-96.8`$, $`-98.2`$ at
$`\eta=0.04,0.02,0.01`$ for $`s/t=0.376`$ and $`-73.9`$, $`-75.0`$,
$`-75.6`$ for $`s/t=2.5`$. In both timelike regions the same quotient
converges for $`z^{0.2}`$ at $`|s/t|=2.5`$.

An outside check: the single poles that pySecDec found for the box
(`external/pysecdec/README.md`, $`|s|=1.0928`$, $`|t|=2.9072`$, with the
factor $`|t|^\eta`$) are $`4.6207387769`$ at $`p=0`$ and
$`4.5090331307`$ at $`p=\tfrac15`$; the closed form of (a) gives
$`4.6207387769`$ and $`4.5090331307`$. With a timelike diagonal, in
pySecDec's convention, it gives $`4.6207387769-6.2831853072i`$ against
$`4.6207387783-6.2831853081i`$ ($`t>0`$) and
$`4.6207387761-6.2831853087i`$ ($`s>0`$).

**Theorem U (uniformity in the square).** Let $`F`$ satisfy the hypothesis
of Lemma 3 with $`W>2\pi+0.8`$, let $`\sigma_0=1/(2m)`$ and fix
$`\eta_0<\tfrac12-\sigma_0`$. There is a constant $`C_F`$ such that for
every light-like square, in each of the three regions, and every
$`0<\eta\le\eta_0`$,

```math
\big|\epsilon^2st\,I_\eta[F]-4\,M[F]\big|\ \le\ C_F\,\eta\,\Big(1+\big|\log|s/t|\big|\Big),
```

with $`I_\eta`$ normalised as in step A. The three benchmark weights and
the published three-loop weight satisfy the hypothesis.

So the double pole is $`4M[F]/(st)`$ uniformly in the square, and the
single pole grows at most like $`\log|s/t|`$ as the square degenerates.
The logarithm cannot be removed: for $`F=1`$,
$`\partial_\eta N_\eta|_{\eta=0}=2\log(s/t)+{\rm const}`$, the familiar
$`-2\log(st)/\epsilon`$ of the box. The condition on $`W`$ makes
$`W>\Phi`$ at every square: with spacelike diagonals
$`\Phi\le2\pi+4e`$ and (D) requires $`e<0.2`$; with a timelike diagonal
$`\Phi\le2\pi+0.1908`$ (GATE_6_PHASE).

*Proof.* Write $`x=s/t=|x|e^{i\theta}`$ with $`\theta=0`$ (spacelike
diagonals), $`\theta=\pi`$ ($`s>0`$) or $`\theta=-\pi`$ ($`t>0`$),
$`N_\eta(p;x)`$ for the function of Lemma 4 and
$`N_0(p)=4\sin\pi p/(\pi p)`$. Let $`p=\sigma+i\tau`$, $`|\sigma|\le\sigma_0`$,
$`0<\eta\le\eta_0`$. Constants $`C`$ and $`a`$ depend on $`\sigma_0,\eta_0`$
only.

(a) *Reflection.* In the integral of Theorem M (i) substitute
$`\zeta\to\eta-\zeta`$, which maps the line $`\operatorname{Re}\zeta=\eta/2`$
to itself. Since
$`G(\eta-\zeta;p,x)=x^{\eta}\,G(\zeta;-p,1/x)`$, with $`x^\eta=e^{\eta\log x}`$,
$`\log x=\log|x|+i\theta`$ and $`(1/x)^\zeta=e^{-\zeta\log x}`$, and since
the prefactor is even in $`p`$,

```math
N_\eta(p;x)=x^{\eta}\,N_\eta(-p;1/x).
```

Here $`1/x`$ has the argument $`-\theta`$; the formulas of Theorem M (i)
and the estimate below hold for $`|\theta|\le\pi`$.

(b) *$`|x|\ge1`$.* By Theorem M (i), $`N_\eta=c_\eta(R+J)`$ with
$`c_\eta=\eta^2/(\Gamma(2\eta)\Gamma(1+p)^2\Gamma(1-p)^2)`$. Using
$`\eta^2\Gamma(\eta)^2/\Gamma(2\eta)=2\eta\,a_\eta`$,
$`a_\eta=\Gamma(1+\eta)^2/\Gamma(1+2\eta)`$, and
$`-2\psi(\eta)=2/\eta-2\psi(1+\eta)`$,

```math
c_\eta R=\frac{a_\eta\,b_\eta(p)}{\Gamma(1+p)\Gamma(1-p)}\,\big[4+2\eta\,\Lambda\big],\qquad
b_\eta(p)=\frac{\Gamma(1-p-\eta)}{\Gamma(1-p)},\quad
\Lambda=\log x-2\psi(1+\eta)-2\gamma_E-\psi(1+p)+\psi(1-p-\eta).
```

Now $`|a_\eta-1|\le C\eta`$. For $`\operatorname{Re}z\ge a_0:=\tfrac12-\sigma_0-\eta_0>0`$,
$`\operatorname{Re}\psi(z)\ge\psi(a_0)`$, because
$`\operatorname{Re}\psi(a+i\tau)=\psi(a)+\sum_{n\ge0}\tau^2/[(n+a)((n+a)^2+\tau^2)]`$,
and $`|\psi(z)|\le C(1+\log(1+|\operatorname{Im}z|))`$ for
$`\operatorname{Re}z`$ in a compact subset of $`(0,\infty)`$. Since
$`\log b_\eta=-\int_0^\eta\psi(1-p-t)\,dt`$, this gives
$`|b_\eta|\le e^{C\eta}`$ and $`|b_\eta-1|\le C\eta(1+\log(1+|\tau|))`$;
also $`|\Lambda|\le\log|x|+C(1+\log(1+|\tau|))`$. With
$`|\Gamma(1+p)\Gamma(1-p)|^{-1}=|\sin\pi p/(\pi p)|\le Ce^{\pi|\tau|}/(1+|\tau|)`$,

```math
|c_\eta R-N_0|\le C\,\eta\,\big(1+\log|x|\big)\,e^{\pi|\tau|}.
```

For the other term, $`\eta^2/\Gamma(2\eta)\le2.3\,\eta^3`$,
$`|\Gamma(1+p)\Gamma(1-p)|^{-2}\le Ce^{2\pi|\tau|}`$, and
$`|J|\le C|x|^{-1/2}(1+|\tau|)^{a}e^{-\pi|\tau|}`$: this is the estimate of
Theorem M (ii), in which $`|x^\zeta|=|x|^{-1/2}e^{-\theta y}\le|x|^{-1/2}e^{\pi|y|}`$
on $`\operatorname{Re}\zeta=-\tfrac12`$, and which for $`J`$ alone is
uniform for $`0\le\eta\le\eta_0`$, the integrand of $`J`$ having no
singularity at $`\eta=0`$ (the real parts of the arguments of its Gamma
functions are $`-\tfrac12`$, $`\eta+\tfrac12`$, $`\tfrac32+\sigma`$ and
$`\tfrac12-\sigma-\eta\ge a_0`$). So
$`|c_\eta J|\le C\eta^3(1+|\tau|)^{a}e^{\pi|\tau|}`$, and

```math
\big|N_\eta(p;x)-N_0(p)\big|\le C\,\eta\,\big(1+\log|x|\big)\,(1+|\tau|)^{a}\,e^{\pi|\tau|}\qquad(|x|\ge1).
```

(c) *$`|x|\le1`$.* By (a), and because $`N_0`$ is even,

```math
N_\eta(p;x)-N_0(p)=x^{\eta}\big[N_\eta(-p;1/x)-N_0(-p)\big]+\big(x^{\eta}-1\big)N_0(p).
```

$`|x^\eta|=|x|^{\eta}\le1`$, and
$`|x^\eta-1|\le\eta|\log x|\le\eta(|\log|x||+\pi)`$ because
$`\operatorname{Re}(\eta\log x)\le0`$. With (b) applied to $`(-p,1/x)`$,
the bound of (b) holds for $`|x|\le1`$ with $`|\log|x||`$ in place of
$`\log|x|`$.

(d) *The weight.* At every square the certificate holds for a suitable
contour (GATE_6_CONTOUR section 9, GATE_6_PHASE section 7.1) and
$`\Phi<W`$, so by steps A to C
$`\epsilon^2st\,I_\eta[F]=\sum_\pm\int_{\operatorname{Re}p=\mp\sigma_0}c_\pm(p)\,u_\eta N_\eta(p;x)\,dp`$,
and by step D $`4M[F]`$ is the same expression with $`N_0`$. In the region
$`t>0`$ the integrand has $`u_\eta=e^{i\pi\eta}`$; since
$`|e^{i\pi\eta}-1|\le\pi\eta`$ and $`|N_\eta|\le|N_0|+|N_\eta-N_0|`$, the
bound of (b) and (c) holds for $`u_\eta N_\eta-N_0`$ with a larger
constant. The lines $`\mp\sigma_0`$ and the coefficients $`c_\pm`$ depend
on $`F`$ only; the contour, and the lines of step A that depend on
$`\eta`$, enter only through the identity. Subtracting,
with $`|c_\pm|\le Ce^{-(W-\delta')|\tau|}`$ and $`W-\delta'>\pi`$,

```math
\big|\epsilon^2st\,I_\eta[F]-4M[F]\big|\le C\,\eta\,\big(1+|\log|x||\big)\int(1+|\tau|)^{a}e^{-(W-\delta'-\pi)|\tau|}\,d\tau .
\qquad\blacksquare
```

Three remarks. The integral $`I_\eta[F]`$ does not depend on which
admissible contour is used at a square; the constants of the contour,
which vanish as the square degenerates, do not enter the bound. The
bound has $`e^{\pi|\tau|}`$ where the rate quoted under "What double pole
means" has $`e^{2\pi|\tau|}`$. That adds nothing to the hypotheses, since
step A already needs $`W-\delta'>\Phi\ge2\pi`$; the gain is that the
extra condition $`W-\delta'>2\pi+\gamma'`$ for a timelike diagonal is not
needed, and that the constant is uniform. And by (a) the statement is
symmetric under the exchange of $`s`$ and $`t`$, although the
normalisation ($`|t|=1`$) is not: in units $`|s|=1`$ the quantity is a
phase times $`N_\eta(-p;1/x)`$, to which (b) and (c) apply. The two
normalisations differ by $`|x|^\eta`$, which is consistent because the
bound is informative only for $`\eta|\log|x||\lesssim1`$.

Numerically, with `box_continued` at 30 digits: for $`|s/t|`$ from
$`10^{-12}`$ to $`10^{12}`$, $`\eta`$ from 0.3 to $`10^{-4}`$ and
$`p=0`$, $`0.15`$, $`-0.1+1.5i`$, $`0.16-4i`$, the ratio
$`|N_\eta-N_0|/[\eta(1+|\log|s/t||)e^{\pi|\tau|}]`$ is on this range at
most 2.4 with spacelike diagonals (attained at the edge of the range; for
$`|x|\to\infty`$ it tends to $`2a_\eta b_\eta|N_0|/4`$, about 2.5 at
$`p=0.15`$, $`\eta=0.3`$) and 6.7 with a timelike diagonal (this is
$`|4\gamma_E+2\pi i|=6.694`$, attained at $`p=0`$, $`|x|=1`$,
$`\eta\to0`$); the reflection (a) holds to $`10^{-15}`$ at every one of
those points; and at $`p=0`$,
$`(N_\eta-4)/\eta=2\log(s/t)+2.309`$ at $`s/t=10,10^3,10^6`$, the constant
being $`4\gamma_E`$ (`test_double_pole_is_uniform_in_the_square` repeats a
part of this).

An independent review re-derived (a) to (d): the estimate on
$`N_\eta(p;x)`$ is correct as written, uniformly in $`x`$ and $`\eta`$,
and nothing in (d) depends on the square. With its own Mellin–Barnes code
it reproduced the three numbers above (2.380, 6.694, 2.30886) and the
reflection to $`5\times10^{-15}`$ for $`\theta=0,\pm\pi`$. It found one
error, in the identification used in (d) and in step B: the phase
$`u_\eta`$ and the argument $`-\pi`$ of $`s/t`$ in the region $`t>0`$ were
missing. It confirmed them against the Feynman-parameter integral with
$`T=e^{i\pi}`$ at two points, with $`\eta=0.4`$ and $`0.3`$ (agreement
$`3\times10^{-9}`$; with the argument $`-\pi`$ but without the phase the
relative difference is of order one, and with the earlier expression it
is 0.01 and 0.14). They are now in the text; the theorem and its bound
are not affected. The repository repeats the comparison through the
exchange of $`s`$ and $`t`$: $`e^{i\pi\eta}N_\eta(p;|x|e^{-i\pi})`$ from the
Mellin–Barnes form against $`|x|^\eta`$ times the Feynman-parameter
value at $`(-p,1/|x|)`$ with $`s>0`$
(`test_region_with_t_timelike_carries_a_phase`).

![The ratio bounded in Theorem U over 24 decades](figures/uniformity.png)

**An outside check by sector decomposition.** The parametric integral of
Proposition 8 is the massless box with propagator powers
$`(1+p,1-p,1+p,1-p)`$ in $`D=4-2\epsilon`$, $`\epsilon=-\eta`$, which
pySecDec evaluates as a Laurent series in $`\epsilon`$ by a method that
shares nothing with the Mellin–Barnes form. Its three coefficients are
the Taylor coefficients in $`\eta`$ of $`(-t+i0)^\eta N_\eta(p;s/t)`$,
computed here from the form continued through $`\eta=0`$
(`external/pysecdec/box_laurent.py`; $`s=\mp1.0928`$, $`t=\mp2.9072`$):

| Region, $`p`$ | Double pole | Single pole | Finite part | Largest difference |
| --- | --- | --- | --- | --- |
| $`s,t<0`$, $`p=0`$ | $`4.0000000000`$ | $`4.6207387769`$ | $`-10.9692390934`$ | $`3\times10^{-11}`$ |
| $`s,t<0`$, $`p=\tfrac15`$ | $`3.7419571352`$ | $`4.5090331307`$ | $`-10.8741132238`$ | $`6\times10^{-11}`$ |
| $`t>0`$, $`p=0`$ | $`4.0000000000`$ | $`4.6207387783-6.2831853081i`$ | $`-10.9692390856-4.1843876178i`$ | $`8\times10^{-9}`$ |
| $`s>0`$, $`p=0`$ | $`4.0000000000`$ | $`4.6207387761-6.2831853087i`$ | $`-10.9692390962-10.3320913724i`$ | $`6\times10^{-9}`$ |

The numbers shown are pySecDec's; the last column is the largest
difference from the proved coefficients. Every difference is within
pySecDec's own error estimate, except that two of the double poles
differ by $`10^{-15}`$, the rounding of double precision. The double pole is
$`4\sin\pi p/(\pi p)`$, to 15 digits. With a timelike diagonal pySecDec
gives the invariants $`+i\delta`$ where these documents give $`x^2`$ the
prescription $`-i0`$, so for real $`p`$ its values are the complex
conjugates; the table is in pySecDec's convention. The two timelike
regions have the same double and single pole and differ in the finite
part, by $`2\pi i\log|s/t|`$: this is the term of order $`\eta^2`$
discussed in step B, and pySecDec reproduces the corrected
identification for $`t>0`$ ($`-4.18439i`$) and not the earlier one
($`-10.33209i`$).

**What this argument does and does not use.** Steps A to D use the contour,
the Mellin–Barnes evaluation and the identity
$`M[z^p]=\sin\pi p/(\pi p)`$. They do not use the edge statement of
GATE_6_CLOSURE, Lemmas 1 and 2, or Proposition 5. The result is the rule of
Arkani-Hamed, Henn and Trnka, extended from powers to the class of
Lemma 3. The edge statement explains where the circle comes from; it is not
a step of this proof.

## 6. Pinch surfaces (the regions away from the edges)

**Proposition 5.** The only points at which the integration contour is
pinched are the four closed edge segments.

*Argument.* All four propagators, and the weight through $`L`$, carry the
same $`-i0`$. A pinch at a real point requires weights $`\lambda_i>0`$ on the
invariants that vanish there with
$`\sum_i\lambda_i\,\partial_{x_0}x_{0i}^2=0`$, that is
$`\sum_i\lambda_i(x_0-x_i)=0`$: $`x_0`$ is a convex combination of the
$`x_i`$ involved and is null-separated from each. With
$`x_0=x_2-ap_1+(c+d)p_2+dp_3`$ the four invariants are explicit polynomials
(`landau_pinch_analysis`):

- two adjacent points: both invariants vanish on the whole segment between
  them, which is the edge;
- two opposite points: on the diagonal the invariants are $`s(a-1)^2`$ and
  $`sa^2`$, which vanish only at its ends;
- three points: the only solution is the cusp;
- four points: no solution.

Infinity is not a singular point, because $`d^4x_0/\prod x_{0i}^2`$ is
invariant under conformal inversion. The weight adds no singular surfaces:
on the sheets reached, $`f`$ is singular only over $`z=0,\infty`$
(Proposition 1 removes $`z=-1`$), which are the same light cones.

Where the contour is not pinched it can be displaced into the complex
domain, the integrand is bounded there, and the regulated integral is
analytic in $`\epsilon`$ at $`\epsilon=0`$. So poles arise only from the
edges: a single pole from the interior of each edge, with the coefficient of
section 3, and a double pole only from the ends. $`\blacksquare`$

This is the standard Landau and Coleman–Norton reasoning. The displacement
of the contour is constructed explicitly in
[GATE_6_CONTOUR.md](GATE_6_CONTOUR.md). The restriction to *convex* combinations is
the same fact as the vanishing of the edge jump off the segment found in
section 2.

## 7. Summary of status

| Statement | Status |
| --- | --- |
| Exact form of the four invariants in $`(\alpha,\beta,\rho,\theta)`$ | Proved (identity), tested at every cusp and region |
| Edge statement at every cusp, edge and region | Computed to $`10^{-8}`$ |
| Collinear limit with rate $`r\log^{k+1}`$ (Lemma 1) | Proved for interior points of an edge |
| Exact fourth propagator (Lemma 2) | Proved; rate confirmed numerically |
| $`\bar F^{(2)}`$ regular at $`z=-1`$, holomorphic for $`\vert {\rm Im}L\vert <3\pi`$ | Proved (inversion relations and Landen's identity) |
| Edge chain with $`\bar F^{(2)}`$ gives $`-11\pi^4/15`$ | Computed to $`10^{-8}`$ |
| $`\vert \arg z\vert \le2\pi`$ at real points | Proved in all regions (GATE_6_CONTOUR, Lemma P) |
| $`\vert \arg z\vert `$ on the contour | Proved: $`2\pi+4e`$ for spacelike diagonals; with a timelike diagonal $`3\pi-0.3`$ (Lemma Q), and at most $`2\pi+0.1908`$ for every square, exactly $`2\pi`$ for $`r\ge2R`$, under further conditions on the constants verified in interval arithmetic (GATE_6_PHASE). Measured on the contours surveyed: $`2\pi`$. Not a property of the construction: admissible constants exist with an excess of order $`10^{-7}`$ |
| Hard cutoff equals $`\log^2\times M[F]`$ | **False** for growing weights (section 4) |
| Local dimensional density $`\to2\pi i\,M[z^p]`$ | Closed form, checked numerically |
| $`L[z^p]=M[z^p]`$ for the whole integral | Mellin–Barnes (GATE_6_FUNCTIONAL) |
| Uniform bound $`e^{\pi\vert {\rm Im}\,p\vert }`$ times a power, on the regulated integral (Lemma 4) | Proved for both signs of $`s/t`$ |
| Growth of $`\bar F^{(2)}`$ on its cover (Lemma 3′) | Proved |
| Double pole uniform in the square: $`\vert\epsilon^2st\,I_\eta[F]-4M[F]\vert\le C_F\,\eta\,(1+\vert\log\vert s/t\vert\vert)`$ for every square, all regions (Theorem U) | Proved from the Mellin–Barnes form, given the identity at each square; independently checked. The logarithm is necessary |
| The published three-loop weight, planar and non-planar: holomorphic for $`\vert {\rm Im}L\vert <3\pi`$ with growth $`(1+\vert L\vert )^6`$ | Proved (THREE_LOOP_WEIGHT: exact expansion at $`z=-1`$ in rational arithmetic) |
| Extension to $`\bar F^{(0)},\bar F^{(1)},\bar F^{(2)}`$ (Lemma 3, steps A to D) | Proved at every square where the certificate passes: verified in interval arithmetic over the ranges of $`s/t`$ given in section 5 |
| The edge statement implies the double pole | Proved for the cusp-local model, from the Lorentzian domain (CUSP_LOCAL_MODEL section 8). For the full integral the reduction to four cusp-local models is proved for the parametric integral. In position space the integrand reduces exactly to two edge pieces, each equal to its two end terms up to a single pole (CUSP_LOCAL_MODEL sections 9 to 11): this gives the double pole $`4M[F]`$ for $`z^p`$ and for the three benchmark weights with spacelike diagonals, as an iterated integral and as the limit $`\varepsilon\to0`$ of the real integral (CUSP_LOCAL_MODEL sections 12 and 13). With a timelike diagonal both edge pieces are derived in position space for $`z^p`$, $`|\operatorname{Re}p|<1-\eta`$, with the displacement removed last (as an iterated integral, equal to the unordered integral where that converges absolutely, CUSP_LOCAL_MODEL Lemma 13.1), and by superposition for the three benchmark weights (CUSP_LOCAL_MODEL sections 11.5 and 14) |
| Only the edges pinch the contour (Proposition 5) | Algebra exact; displacement constructed |
| Global absolutely convergent contour (Proposition 6) | Constructed for every square in all three regions; proved with explicit constants; absolute integrability proved for polynomially bounded weights and for $`z^p`$ with $`\vert {\rm Re}\,p\vert <\eta`$ |
| Regulated integral of $`z^p`$ on the contour equals the Mellin–Barnes form | Proved for $`\vert {\rm Re}\,p\vert <\eta`$, where the certificate passes (GATE_6_CONTOUR sections 11 and 12) |
| Meromorphy in $`\eta`$ near 0, a pole of order at most two (Theorem M) | Proved for the weights of Lemma 3, all regions, where steps A to C apply; independently checked |
| The single pole: $`\epsilon^2st\,I_\eta[F]=4M[F]+2\eta[(\log(s/t)+2\gamma_E)M[F]+M_{\log}[F]]+O(\eta^2)`$ (Corollary M′) | Proved from the proof of Theorem M, all regions; independently checked. It is the sum of the two edge pieces, each with no single pole beyond that of the regulated circle functional, proved separately from the one-dimensional form (CUSP_LOCAL_MODEL section 11.5) |
| The regulated box by sector decomposition (pySecDec, an outside code) | Double pole, single pole and finite part agree with the expansion to $`10^{-10}`$ (spacelike) and $`10^{-8}`$ (timelike); its single poles are those of Corollary M′ (`external/pysecdec`) |
| The two cycles as chains | Not in this document: GATE_6_GLOBAL section 7, where they are compared in the cusp-local model, in tubes around the edges, and one divisor at a time outside them, but not globally |

**What would complete it.** Review by someone who works with these
integrals. An internal review found gaps, which are repaired above; no step
is now known to be unproved. A second internal review of the repairs found
them correct in substance and asked for the qualifications now stated: the
dependence on the certificate, the strip width for $`\bar F^{(2)}`$, and the
scope of Proposition 8. A later review of steps A to D together with
sections 11 and 12 of GATE_6_CONTOUR re-derived each step and found the
ranges of $`p`$ and $`\eta`$, the lines of the $`p`$ integral and the use
of $`\Phi`$ against $`W`$ consistent with what Proposition 8, Lemma 8′ and
Lemmas 13 and 14 deliver; it corrected the sign of the measure
normalisation ($`d^Dx_0/(-i\pi^{D/2})`$ with the prescription $`x^2-i0`$).
The certificate on which the result depends is now verified for every
light-like square, and the properties of the contour in $`D`$ dimensions
are written out in full (GATE_6_CONTOUR section 13 and Appendix A).

## 8. Reproduce

```bash
PYTHONPATH=src pytest -q tests/test_gate6_bounds.py      # about 3.5 minutes
PYTHONPATH=src pytest -q tests/test_single_pole.py       # Corollary M' and the edge pieces, about three minutes
PYTHONPATH=src python -m examples.lorentzian_all_cusps
PYTHONPATH=src python -m geocusp.solver uniform --region=-+ --eta 1e-3   # Theorem U over 24 decades of |s/t|
PYTHONPATH=src python -m geocusp.solver singlepole --exponent -0.3 --T 1.7   # the single pole, three ways
PYTHONPATH=src python scripts/make_gate6_figures.py uniformity
```
