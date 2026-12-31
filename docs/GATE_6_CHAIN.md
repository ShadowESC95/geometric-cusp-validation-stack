# Gate 6: the spacelike contour as an identity of chains (Proposition CH)

*Status: proved for every square with both diagonals spacelike and $`\tfrac14\le T\le4`$ ($`T`$ is the ratio $`t/s`$; both edge pieces included),* for $`z^p`$ with $`p`$ not an integer, $`|\operatorname{Re}p|<\min(\eta,\tfrac12-\eta)`$, $`0<\eta<\tfrac12`$, conditional on the results
listed under *What the proposition depends on*, which have had internal review only. Not shown for other squares. The numerical tests under *Evidence* were made at a few squares only. No specialist has read it. It does not close condition 2 of Gate 6 (*What it does not say*).

This page states and proves one identity: with both diagonals spacelike and the weight $`z^p`$, the Lorentzian contour equals the six corner tori with explicit coefficients, plus an
explicit remainder that contributes at most a simple pole, plus a boundary. The lemmas and propositions named by letters without a link are in [GATE_6_GLOBAL](GATE_6_GLOBAL.md) section 7
and [GATE_6_PROOF](GATE_6_PROOF.md) section 6. Runs and reviews are numbered as there. All reviews are internal. In earlier texts this statement was called "Proposition K"; that name
belongs to a result on twisted cohomology in GATE_6_PROOF part 11.

## The statement

**Proposition CH (the contour as an identity of locally finite chains).**

*Setting.* Keep the setting of the assembled argument (GATE_6_PROOF section 6, run 41):
- both diagonals spacelike, a square with the certificate;
- $`0<\eta<\tfrac12`$, and $`p\notin\mathbb Z`$ with $`|\operatorname{Re}p|<\min(\eta,\tfrac12-\eta)`$;
- radii satisfying the conditions (C1) to (C8) below, chosen separately for the two edge pieces: at $`T`$ for the piece
  $`0<\beta<1`$, and at $`T'=1/T`$ for the piece $`-T<\beta<0`$, which Lemma O carries to the first form with $`T`$ replaced by
  $`1/T`$ (review 51: earlier versions certified the first piece only). The two pieces' faces at $`\beta=0`$ need not
  match. Each is a chain of kind (b), part of $`V`$ (Lemma K3).

Let $`\mathcal L_p`$ be the local system of $`z^p\Omega`$ on $`X'`$ (Lemma P). Then, as locally finite chains in $`X'`$ with
coefficients in $`\mathcal L_p`$,

```math
\pi_*\Sigma=\sum_cc_c\,\tilde T_c+R^\sharp+\partial W ,
```

where:
- $`c`$ runs over the six corners of the two edge pieces (the second piece by Lemma O);
- $`\tilde T_c`$ is the lift of $`S_{R_1}\times S_{R_2}\times\ell`$, with Lemma T4 part 2's radii.
  - The torus is compact in $`Z`$. Its lift is locally finite in $`X'`$, with ends on $`\mu=0`$ only. It is not a twisted cycle for $`\eta\ne0`$.
  - It differs from the lift of Lemma T3's $`T_C`$ by a chain $`c_{\lambda_2}[\beta_0,R_1]\times S_{R_2}\times\ell`$ of kind (a1)
    and faces of kind (b) (Lemma T3 part 3), so the two have the same double pole. Review 47 found the difference
    non-zero, so $`T_C`$ itself would leave that chain in $`R^\sharp`$.
  - It carries the orientation sign of its corner row (*Orientations and signs*): $`+1`$ at a near end in the order
    $`(\beta,y,x)`$, and $`-1`$ at a far corner in the order $`(b,Y,x)`$, with $`\beta,y,b,Y`$ counterclockwise and $`x`$
    clockwise. The same signs hold for Lemma O's piece in its relabelled coordinates.
- $`c_c=c_{\lambda_1}c_{\lambda_2}`$, $`c_\lambda=(e^{2\pi i\lambda}-1)^{-1}`$, with $`(\eta,\eta)`$ at a near end and
  $`(2\eta,\eta)`$ at a far corner;
- $`R^\sharp`$ is the sum of the chains of kinds (a1) and (a0) of Table K and of the chains of kind (b) of Lemma K3. The entries marked (b) in Table K only point to Lemma K3's list; rows N5 and F6 and the faces
  over $`\beta=0`$ in X1 are the pieces of its chains $`V`$ and $`-Z_b\times\partial Z_c`$. The signs are those of *Orientations and signs*. The three kinds are:
  - (a1) $`c_\lambda`$ times a chain with one circle of a radial coordinate, on which the form is dominated by an
    integrable function uniformly for the radial coordinate on the closed disc and $`\eta`$ near 0;
  - (a0) a chain with no circle and no factor, absolutely integrable uniformly for $`\eta`$ near 0;
  - (b) a chain on which every holomorphic 5-form vanishes, possibly with a factor $`c_\lambda`$. Two kinds occur:
    J1 and J2 faces (Lemma J), and chains with one coordinate fixed at a real value.

*Consequences.*
- $`\int_{R^\sharp}z^p\Omega`$ converges absolutely, continues in $`p`$ as in run 41 ("The ranges"), and has at most a
  simple pole at $`\eta=0`$.
- $`R^\sharp`$ is not closed, so no regularised period of it alone is claimed.
- The double pole of $`\int_\Sigma z^p\Omega`$ is that of $`\sum_cc_c\int_{\tilde T_c}z^p\Omega`$. At fixed $`p`$ with $`\operatorname{Re}p\ne0`$ the limit $`\eta\to0`$ leaves the range above, so this too uses the continuation in $`p`$ of run 41. For $`\operatorname{Re}p=0`$ it does not (Proposition OL, *The order of the limits*).

**Table K** (the edge piece $`0<\beta<1`$; $`b=1-\beta`$; $`R_x=R_b`$ by (C5); "caps" are the faces $`\{r_t\}\times\mathrm{Reg}`$
of A″ part 2 at the tube radius, with $`y`$ fixed, hence of kind (b); in a row with a radial circle a cap enters as $`c_\lambda S\times`$cap and $`c_\lambda D\times\partial`$cap, Lemma K3).

| # | Piece of $`K'`$ at real base points | Radial coordinate, exponent | Pieces of $`R^\sharp`$ it gives | Holomorphy and domination |
| --- | --- | --- | --- | --- |
| N0 | near square $`(0,R]_\beta\times(0,\tilde R]_y\times\ell`$ | $`\beta`$, $`y`$; $`\eta,\eta`$ | the corner term; Lemma T4 part 2's two one-factor chains (b, a coordinate fixed) | T′ (bidisc), Lemma T4 part 1 (near) |
| N1 | near band $`(0,R]_\beta\times[\tilde R,\tilde R/(1-\beta)]_y\times\ell`$, inside R′'s tube | $`\beta`$; $`\eta`$ | $`c_\eta S_R\times\text{band}\times\ell`$ (a1); J2 faces at the band's edges (b); caps (b) | T′ with $`\tilde R/(1-R)\le R`$; Lemma T4 part 1 (near) at $`(R,\tilde R/(1-R))`$ |
| N2 | near arcs $`B`$ and joins $`J`$ of Lemma A‴, $`\beta<R`$ | $`\beta`$; $`\eta`$ | $`c_\eta S_R\times(B\cup J)`$ (a1); J2 faces (b) | arcs and joins: Lemma T4 part 1 (near). The joins lie on $`\lvert y\rvert=r_t`$ with $`\lvert x\rvert<1`$ (A‴ item 3); Lemma Q″ does not cover them, since $`\lvert u_3\rvert`$ reaches $`2.4\tilde R`$ there (review 48) |
| N3 | $`\beta`$-region of R part 1: $`\beta<R`$, $`\nu<\nu_1`$, $`u_3+\nu\ge\tilde R`$, R′'s keyhole | $`\beta`$; $`\eta`$ | $`c_\eta S_R\times C^\beta`$ (a1); J2 faces over $`\nu=\nu_1`$ and $`u_3+\nu=\tilde R`$ (b) | Lemma Q″ part 2; decay $`O(u_3^{-4})`$ on the lips, uniformly (step 4) |
| N4 | $`\rho`$-region of R part 1: $`\nu\ge\nu_1`$, $`\rho<R\nu_1`$ | $`\rho`$; $`\eta`$ | $`c_\eta S_{R\nu_1}\times C^\rho`$ (a1); J2 faces over $`n=1/\nu_1`$ and over $`n\to0`$, that is $`\beta=0`$ at complex $`\rho`$ (b) | as N3 |
| N5 | J1 faces at $`\beta=R`$ (the tube radius $`\tilde R/(1-\beta)`$ against $`R_y`$), at $`\rho=R\nu_1`$, and where the keyhole circle's radius changes from part 1's $`r_0`$ to the capped radius of part 3 (part 1 never meets part 2) | | (b) | Lemma J (J1) |
| M0 | middle tube $`[R,1-R_b]_\beta\times(0,R_y]_y\times\ell`$ | $`y`$; $`\eta`$ (inner only) | $`[R,1-R_b]\times c_\eta S_{R_y}\times\ell`$ (a1); its end faces at $`\beta=R`$ and $`\beta=1-R_b`$ (b); caps (b) | A″, $`\delta_\beta(R_y)<1`$ |
| M1 | middle arcs and joins $`[R,1-R_b]\times(B\cup J)`$ | none | (a0) | A‴ item 3 |
| M2 | middle, outside both tubes and their joins: R's keyhole over $`[R,1-R_b]`$ | none | (a0) | Lemma K2 |
| F0 | far rectangle at corner 1, $`(0,R_b]_b\times(0,R_Y]_Y\times\ell`$, $`y=bY`$ | $`b`$, $`Y`$; $`2\eta,\eta`$ | the corner term; one-factor chains (b); caps (b) | T″ corner 1; Lemma T4 part 1 (corner 1) |
| F1 | arcs and joins of the tube around $`(2,3)`$ at the far end, $`b<R_b`$ | $`b`$; $`2\eta`$ | $`c_{2\eta}S_{R_b}\times(B\cup J)`$ (a1); J2 faces (b) | arcs: Lemma T4 part 1 (corner 1); joins: Lemma Q |
| F3 | far charts outside the tubes: $`b`$-chart ($`P\le A_1`$, $`\alpha/b\le A_3`$, $`c\ge c_1`$), $`\lambda`$-chart, $`\alpha`$-chart | $`b`$, $`\lambda`$, $`\alpha`$; $`2\eta`$ | $`c_{2\eta}S_{R_x}\times C^k`$ for each chart (a1); J2 faces at $`P=A_1`$, $`\alpha/b=A_3`$, $`\alpha/\lambda=A_3`$ (in both charts that meet there), $`c=c_1`$ and the tube boundary $`\lvert U+P\rvert=R_Y`$ (b) | Lemma Q ($`b`$, $`\lambda`$), Lemma Q″ ($`\alpha`$); compact fibres (step 4); run 46 |
| F4 | Lemma M's $`c`$-chart next to $`(3,4)`$, $`c\le c_1`$, outside the tube | $`b`$; $`2\eta`$ | $`c_{2\eta}S_{R_x}\times C^c`$ (a1); Lemma M's side faces, the tube boundary $`\lvert1-x\rvert=c/R_Y`$ and the lips' ends at $`\alpha/b=A_3`$ (b) | Lemma Q′; density $`O(c^\eta)`$ uniformly (step 4) |
| F5 | far rectangle at corner 2 (A″ part 3, $`(b,Y,x)`$, centre $`b\sqrt{T/(T+1)}`$) | $`b`$, $`Y`$; $`2\eta,\eta`$ | the corner term; one-factor chains (b); caps (b) | T″ corner 2; Lemma T4 part 1 (corner 2, valid for $`\lvert x\rvert\le1`$) |
| F5b | the arcs $`B`$ of the tube around $`(3,4)`$ at corner 2, $`b<R_b`$ (missing from the first revision) | $`b`$; $`2\eta`$ | $`c_{2\eta}S_{R_b}\times B`$ (a1); J2 faces (b) | Lemma T4 part 1 (corner 2): the arcs lie at $`\lvert Y\rvert=R_Y`$ with $`x`$ in the closed unit disc |
| F6 | J1 faces at $`b=R_b=R_x`$, among them the face between the $`c`$-chart's fibre and $`F_b`$ over $`c<c_1`$ (step 1); and the face between the same two over $`c=c_1`$, $`b<R_x`$ | | (b) | Lemma J (J1) |
| E0 | tube around $`(3,4)`$ for $`b\ge R_b`$: $`[R_b,1)_b\times(0,R_Y]_Y\times\ell`$ | $`Y`$; $`\eta`$ (inner only) | $`[R_b,1)\times c_\eta S_{R_Y}\times\ell`$ (a1); its end faces at $`b=R_b`$ and at $`b\to1`$, that is $`\beta=0`$ (b; Lemma K3, identities 3 and 5); caps (b) | $`\delta'_b(R_Y)<1`$ |
| E1 | its arcs and joins, $`b\ge R_b`$ | none | (a0) | A‴ item 3 |
| X0 | R part 3's region minus M2 | none | (a0) | Lemma K2 |
| X1 | $`F_0`$; the part of $`V`$ (P′ item 1) over $`\beta=0`$ | | (b) | Theorem L; Lemma J |

Where things are listed:
- $`C_{\rm tube}=\bigcup_bJ_b`$ is in N2, M1, F1 and E1, each join once. Around $`(3,4)`$ with $`b<R_x`$ there are none: the
  $`c`$-chart's fibre runs on (step 1).
- R's keyhole outside the tubes is in N3, N4, F3, F4 (with a circle) and in M2, X0 (without).
- $`R^\sharp`$ replaces the remainder that Proposition P′ and Theorem L call $`\tilde R`$. That remainder was defined
  relative to the corner chains with tails.
- In this proposition $`\tilde R`$ denotes only the radius of R′'s tube.

## Proof

1. *From $`\Sigma`$ to $`K'`$.* $`\Sigma-(K+F_0)=\partial W_0`$ (Theorem L), and $`K=K'+\partial(\bigcup_bE_b)+V`$ with $`V`$ of
   kind (b) (Proposition P′ item 1).
   - $`E_b`$ is the 2-chain in the fibre with $`\partial E_b=K_b-F_b`$. It is the only one: for $`p\notin\mathbb Z`$ the $`\alpha`$ line without the zeros is a connected non-compact surface with a non-trivial
     local system, so it has no non-zero locally finite twisted 2-cycle. So $`E_b`$ is continuous in the base point wherever $`K_b`$ and $`F_b`$ are, that is within each region on which the radii are given by one formula
     (Lemma A‴ item 1). The same holds for $`Z_b`$, $`\partial Z_b=F_b-F^c_b`$, with $`F^c_b`$ the $`c`$-chart's fibre (Lemma K3).
   - At each real base point $`K'`$ has the joined fibre $`F_b`$ of Lemma A‴: A″'s loop inside the tubes, R's keyhole
     outside (with R′'s fixed circle $`r_0`$ in part 1), and the joins $`J_b`$ between.
   - The one exception is $`Z_c=\{b<R_x,\ c<c_1\}`$, where $`K'`$ has the $`c`$-chart's fibre (Lemma M): the loop $`H`$ out to
     $`|Y_2|=Y_{\max}`$, the joining arcs there, and the lips beyond. It has the same ends as $`F_b`$ and no zero lies between them, so the two chains differ by a boundary and by faces over the two real pieces of $`\partial Z_c`$, both of kind (b):
     $`c=c_1`$ with $`b<R_x`$, and $`b=R_x`$ with $`c<c_1`$ (the second was missing; review 51). On the second the $`c`$-chart's fibre meets
     $`F_b`$ with its joins. It is a J1 face and is listed in F6. This fibre has no joins on $`|Y|=R_Y`$.
   - Lemma B's keyholes are replaced by these at real base points, before any complex base point is used.
2. *The tiling, after step 3.* At real base points the rows of Table K tile $`K'`$ once step 3 has written each tube
   piece as a product plus arcs plus caps. The boundaries of the rows are:
   - the tube boundaries ($`|y|=r_t(\beta)`$, $`|U+P|=R_Y`$, $`|1-x|=c/R_Y`$, $`|Y|=R_Y`$);
   - the chart interfaces: $`\nu=\nu_1`$ and $`u_3+\nu=\tilde R`$ in R part 1; $`P=A_1`$, $`\alpha/b=A_3`$,
     $`\alpha/\lambda=A_3`$ in part 2; and $`c=c_1`$ (Lemma M);
   - the radius changes at $`\beta=R`$ and $`b=R_b`$, and the changes of the keyhole circle's radius;
   - the cut at $`|Y_2|=Y_{\max}`$.

   These are real base or fibre conditions, and each point of $`K'`$ off them lies in exactly one row (*Lemma K1*,
   below; accepted by review 50 with changes, which review 51 checked). Run 48b checks the sum numerically: at four cases the rows sum to the edge piece to
   $`2.2\times10^{-9}`$ relative, and that test fixes the sign of every row with a non-zero integral (*Orientations and
   signs*, below). It is a check at four cases.
3. *Inside the tubes.* A″ part 2 is two Cauchy steps at a fixed radial coordinate, so

   ```math
   K^<_\beta=(0,r_t(\beta))\times\ell+B_\beta+\{r_t\}\times\mathrm{Reg}_\beta+\partial(\cdot),
   ```

   with $`r_t`$ Lemma A‴'s profile and the cap $`\{r_t\}\times\mathrm{Reg}_\beta`$ of kind (b).
   - The bounding chain, $`Z_3`$ in Lemma K3, is swept over a range of $`\beta`$. So at each end $`\beta_*`$ of a range the face $`[\beta_*]\times Z_3`$ is left over, of kind (b) (Lemma K3; review 55).
   - A″ part 3 does the same around $`(3,4)`$, at corner 2 and along the edge.
   - The products are the rows N0, N1, M0, F0, F5 and E0.
   - The arcs are in N2, M1, F1, F5b and E1.
4. *The outer stage, region by region.* Take a row of the form $`(0,R_a]\times C_0`$, with $`a`$ the radial coordinate of
   the row's chart and $`C_0`$ its fibre domain, fixed or moving holomorphically with $`a`$ (Lemma M's lips, the
   band's edge $`\tilde R/(1-\beta)`$). Lemma T2 as a chain identity gives

   ```math
   \operatorname{reg}\big((0,R_a]\times C_0\big)=c_\lambda S_{R_a}\times C_0-\partial(c_\lambda D_{R_a}\times C_0)+c_\lambda D_{R_a}\times\partial C_0 ,
   ```

   with $`D_{R_a}`$ Lemma T2's slit disc. The sign of the last term is $`+`$ by the conventions of *Orientations and
   signs*: $`D_{R_a}`$ has dimension 2.

   - *The interface faces.* The last term is a J2 chain (Lemma J). It is kept in $`R^\sharp`$ as kind (b), and not
     cancelled against the neighbouring row's face over the same interface: the two are swept by different maps at
     complex $`a`$ (Proposition P′ item 2). The sum of all rows is closed; the rows are not closed one by one.
   - *Holomorphy.* The identity needs the fibre integral holomorphic on the closed disc $`|a|\le R_a`$. At the
     admissible sets this is explicit everywhere: Lemmas Q, Q′ and Q″ outside the tubes; T′, T″ and Lemma T4 part 1
     inside them.
   - *Domination,* uniform on the closed disc and for $`\eta`$ near 0. Lemma K2, below, gives the bounds for every row; the
     notes here record how they arose. This gives holomorphy of the fibre integral by
     Morera and Fubini (Lemma M), and the boundedness that kind (a1) needs.
     - *N3, N4.* By Lemma Q″ part 2, $`|x_{04}^2|\ge T(1-\delta_Q)(1+u_3)`$ on the lips, and Lemma Q″ part 2's lower
       bounds for $`|x_{01}^2|`$ and $`|x_{02}^2|`$ hold there. The weight $`z^p`$ is bounded, since $`|z|`$ tends to a finite
       non-zero limit as $`u_3\to\infty`$ and $`\operatorname{Im}L`$ is bounded by $`\operatorname{Arg}_B`$.
       - In N3 ($`\nu`$ bounded) the integrand is $`O(u_3^{-4})`$ uniformly.
       - In N4 it is not: as $`n=\beta/\rho\to0`$, $`x_{01}^2`$ and $`x_{02}^2`$ tend to constants and the decay is only
         $`u_3^{-2}`$. The uniform bound is $`C/(u_3(1+u_3))`$, still integrable. (Review 48: at $`n=10^{-4}`$,
         $`|g|u_3^2`$ stays between 0.6 and 0.97 up to $`u_3=10^3`$. The first revision's "$`O(u_3^{-4})`$ uniformly" was false.)
     - *F3.* The fibres are compact. The $`b`$-chart is cut by $`P\le A_1`$, by $`U\le A_3-(1-b)P`$ (the cut
       $`\alpha/b=A_3`$), by the tube boundary and by the keyhole circle. The $`\lambda`$-chart is cut by
       $`q\le1/A_1`$, by $`V\le A_3-1+q\lambda`$ and by the circle. The $`\alpha`$-chart has $`b''<1/A_3`$ and bounded
       $`\tau`$.
       - Apart from the factors $`P^\eta`$ ($`b`$-chart), $`q^{\eta-p}`$ ($`\lambda`$-chart: the $`q`$ of the Jacobian
         cancels that of $`x_{03}^2=qV\lambda^2`$), $`b''^{\,\eta-p}\tau^\eta`$ ($`\alpha`$-chart, as Proposition R part 2
         states; unbounded when $`\operatorname{Re}p>\eta`$ but uniformly integrable, Lemma Q″ part 1) and the branch
         factors on the keyhole, the integrand is continuous on the closed disc times the closed fibre. It does not vanish there (Lemmas Q and Q″).
       - So it is dominated by a constant times those factors, which are integrable uniformly for $`\eta`$ near 0.
     - *F4.* In the $`c`$-chart the fibre in $`x`$ is the loop $`H`$ outside the tube ($`|1-x|\ge c/R_Y`$ fails inside), cut at
       $`|1-x|=c/Y_{\max}`$, the joining arcs on that circle, and the lips beyond the cut up to $`\alpha/b=A_3`$, which
       move with $`b`$ (Lemma M). The first revision left the lips out.
       - The loop and arcs have length at most $`c\,(\pi/R_Y+(\pi+2)/Y_{\max})`$. The first revision's
         $`c\,(2/R_Y+2\pi/Y_{\max})`$ is false for $`c`$ near 0.02 to 0.04 (review 48: length 4.458 against 3.152 at
         $`c=0.028`$).
       - On the lips $`|1-x|\ge c/(A_3-\operatorname{Re}\alpha_4/b)`$ and the integrand per $`dx`$ is bounded as below, with
         a lip length $`O(c)`$.
       - The integrand per $`db\,dc\,dx`$ is $`c^{\eta-1}`$ times a function bounded uniformly on the closed disc
         $`|b|\le R_x`$. The bound comes from Lemma Q′: $`|W|\ge(1-R_x)R_Y`$, $`|u_1|\ge(1-R_x)(1-q)`$, and its item 4 for
         $`\operatorname{Im}L`$, with $`\operatorname{Re}L`$ bounded because $`|W|`$ and $`|u_1|`$ are bounded above.
       - So the density in $`c`$ is $`O(c^\eta)`$ uniformly in $`\eta`$. Lemma Q′'s bare factor $`c^{\eta-1}`$ is not
         uniform and would not suffice.
       - Review 48 measured the density over $`c^\eta`$ at about 100 without the lips and 1.40 for the lips, stable for
         $`c`$ from $`10^{-2}`$ to $`10^{-6}`$, $`\eta=0.3`$, 0.05, 0.01 and three complex $`b`$. Review 47's 85 left the lips out.
   - *Where a tube boundary meets $`x_{03}^2=0`$* (added after review 49). The places are $`\nu\to\tilde R`$ in N3,
     $`P\to R_Y`$ in F3's $`b`$-chart, $`s\to1`$ on the joins of N2, M1, F1 and E1, and the matching points of M2 and X0. (Not F4: there
     $`|x|\ge0.4`$ on $`H`$ and $`|x|\ge1-c_1/Y_{\max}`$ beyond the cut; review 50.)
     Two representatives must be kept apart:
     - *The chain listed here* keeps R's or R′'s circle, also in the strip $`|s-1|\le r_\alpha/r_t`$ (Lemma A‴ item 1, and
       item 4's amendment to part 1 of R′). It stays at distance at least $`r_\alpha`$ from $`\alpha_3`$ (A‴ item 3), so the
       integrand is bounded there, and the statements above about N3 and F3 refer to it.
     - *The chain run 48 integrated* runs the lips up to the tube boundary in that strip, without the circle. The two
       have the same integral at every base point with $`s\ne1`$ (Cauchy). On this one the integrand is
       $`O(|x_{03}^2|^{-1-\operatorname{Re}p})`$, unbounded for every $`p`$ in the range. It is dominated by
       $`C|x_{03}^2|^{-1-\operatorname{Re}p}`$. The integral of that over the fibre and the crossing coordinate is of the order of
       $`\int_0\max(1,d^{-\operatorname{Re}p})\,dd`$, finite because $`\operatorname{Re}p<1`$ (with a factor $`\log(1/d)`$ when $`\operatorname{Re}p=0`$). This is uniform in $`\eta`$ and on the closed radial
       disc, because the crossing does not move with the radial coordinate.
     - *The two agree fibre by fibre, not row by row.* In the strip the join and the keyhole exchange a piece. In one slice
       of review 50 ($`T=1.7`$, $`p=0.2`$, $`\eta=0.3`$, $`\beta=0.02`$, $`\vartheta=\pi/2`$) the join's integral is 8.6 per cent
       smaller for the listed chain. So run 48's separate values for N2J and N3, F1J and F3b, M1J and M2, E1J and X0
       are not those of the listed rows; the sum of each pair is.
   - *At a near end* (N0 to N4), at a fixed transverse angle the map is holomorphic only in $`\sqrt\beta`$ (resp.
     $`\sqrt\rho`$).
     - The rows are therefore taken as lifts over the whole transverse disc (Lemma P item 3).
     - There one turn of $`\beta`$ (or $`\rho`$) maps the disc to itself by $`v\to-v`$, with the factor $`e^{2\pi i\eta}`$
       (Lemma P item 4). So $`S_{R_a}`$ lifts to a closed chain.
     - J2 holds on the slit disc, and the two sides of the slit are glued by $`v\to-v`$ (Lemma J, the remark after J2).
5. *The inner stage.* It applies to the rows M0 and E0 only, at real base points (the corner rows use Lemma T4
   part 2; N1 and the arcs keep their real chains). At each real base point of those rows, Lemma T2 in $`y`$ (or $`Y`$)
   gives

   ```math
   (0,r_t]\times\ell=c_\eta S_{r_t}\times\ell-\partial(c_\eta D_{r_t}\times\ell)+c_\eta D_{r_t}\times\partial\ell ,
   ```

   with $`\partial\ell=0`$.
   - The face $`\{r_t\}\times\ell`$ that the segment ends on is matched by the cap of step 3. This corrects the first
     revision, which said the arcs share it: the arcs' face is $`\{r_t\}\times H`$.
   - The inner stage needs the same lift over the transverse disc as step 4. At a fixed angle the dependence on $`y`$
     goes through $`\sqrt{\rho}\cos\vartheta`$ with $`\rho\propto y`$. At corner 2 the disc is the one centred at
     $`b\sqrt{T/(T+1)}\,e`$.
   - It needs holomorphy in $`y`$ at complex $`\beta`$ (or $`b`$): T′'s bidisc at the near end, T″'s rectangles at the
     far corners, A″'s bounds in the middle and along $`(3,4)`$.
   - The end faces of the swept inner chains at $`\beta=R`$, $`\beta=1-R_b`$ and $`b=R_b`$ are listed in M0 and E0.
6. *The corner terms.* By Lemma T4 part 2,

   ```math
   (0,R_1]\times(0,R_2]\times\ell=c_cS_{R_1}\times S_{R_2}\times\ell-c_{\lambda_2}[R_1]\times D_{R_2}\times\ell+c_{\lambda_1}D_{R_1}\times[R_2]\times\ell+\partial(\cdot).
   ```

   - The two one-factor chains have a coordinate fixed at a real value, so the form restricts to zero there: kind (b).
   - So $`P_p(Q_c)=c_c\int_{\tilde T_c}z^p\Omega`$ exactly, with $`\tilde T_c`$ the lift of $`S_{R_1}\times S_{R_2}\times\ell`$.
7. *Lifting.* Lemma P lifts every identity above.
   - Most lift as they stand. Corner 2 of T″, part 3 of A″ and part 2 of R lift over $`Z`$ with a centre other
     than 0.
   - The pieces of $`R^\sharp`$ lift to pieces of the same kind.
8. *Kinds and integrals.*
   - (a1): $`c_\lambda`$ times an integral holomorphic and bounded near $`\eta=0`$, by the dominations of step 4, so at
     most a simple pole.
   - (a0): analytic at $`\eta=0`$, by absolute integrability uniform in $`\eta`$ (Lemma K2).
   - (b): zero.
   - The tori: Lemma T3 part 3 and Propositions T‴ and T⁗, with weights $`1,\tfrac12,\tfrac12`$ per edge piece and
     the sign of example 36. $`\blacksquare`$

## Lemma K1: the tiling

**Lemma K1.** Assume (C1) to (C8), and put $`k=\sqrt{T/(T+1)}`$. After step 3, $`K'`$ is, up to the caps, the end faces $`[\beta_*]\times Z_3`$ (Lemma K3) and a boundary, the union of three
parts: the products and arcs over $`Z_2`$ and $`Z_3`$, the joins, and $`W`$ (defined below). Each part is tiled by its rows
in Table K, up to sets of lower dimension in that part. (Changed after review 50. The joins lie on the tube boundaries, so the
earlier "off the boundaries of step 2" said nothing about them. The earlier extra hypothesis $`\sqrt{c_1}<k`$ is now part of
Lemma M's fourth condition, in (C5).)

*The fibre.* Over a real base point $`(\beta,\rho,\vartheta)`$ the fibre of $`K'`$ is:
- over $`Z_c=\{b<R_x,\ c<c_1\}`$, the $`c`$-chart's fibre (Lemma M): the loop $`H`$, cut at $`|Y_2|=Y_{\max}`$, the joining
  arcs, and the lips on to infinity;
- elsewhere, $`F_b`$ of Lemma A‴.

Let $`s_2,s_3`$ be Lemma A‴'s $`s`$ for the two tubes, and $`Z_i=\{s_i<1.4\}`$ the base points where tube $`i`$ has a chord.
The fibre is made of chords (over $`Z_2`$, $`Z_3`$), joins (over $`Z_2`$, and over $`Z_3`$ with $`b\ge R_x`$) and the rest, $`W`$, which lies outside the tubes.

*Proof.*
1. *Charts.* At real base points, with $`\tilde\rho=\rho/\beta`$:
   - $`\alpha-\alpha_2=y`$, so near the near corner $`|y|=\tilde R/(1-\beta)`$ is $`|u_3+\nu|=\tilde R`$, and $`s_2=\nu/\tilde R`$;
   - for $`b<R_b`$, $`s_2=P/R_Y`$; and $`s_3=c/R_Y`$ for every $`b`$, since $`\alpha_3-\alpha_4=bc`$.
2. *The zones are disjoint, and lie where the rows put them.*
   - *$`\beta<R`$.* On $`Z_2`$, $`\nu<1.4\tilde R\le\nu_1`$ by (C7), so $`Z_2`$ lies in N3's base. By (C7) part 1's base
     misses $`Z_3`$. So $`Z_2\cap Z_3=\emptyset`$.
   - *$`R\le\beta\le1-R_b`$.* (C4).
   - *$`b<R_b=R_x`$.* From $`|\sqrt\beta\,\tilde v-ke|^2=c(T+1-b)/(T+1)`$ with $`|\tilde v|^2=P`$: on $`c\le c_1`$,
     $`(k-\sqrt{c_1})^2\le P\le(k+\sqrt{c_1})^2/(1-R_x)<A_1`$ (Lemma M's third condition). With its fourth and
     $`c_1\ge2.4R_Y`$, $`P>c_1/2+R_Y\ge2.2R_Y`$ there. So $`Z_2`$ ($`P<1.4R_Y`$) misses $`Z_c`$, and
     $`Z_3`$ ($`c<1.4R_Y<c_1`$) lies in $`Z_c`$.
3. *Chords and joins.* The three ranges $`\beta<R`$, $`R\le\beta\le1-R_b`$ and $`b<R_b`$ are disjoint and cover
   $`(0,1)`$, since $`R+R_b<1`$ (C4).
   - Over $`Z_2`$ they give, for the chords after step 3: N0 with N1 (split at $`|y|=\tilde R`$) and N2's arcs; M0 with
     M1's arcs; F0 with F1's arcs. For the joins: N2, M1, F1.
   - Over $`Z_3`$ the split is at $`b=R_b`$: F5 with F5b, and E0 with E1's arcs. The joins are E1's; for $`b<R_x`$ there are
     none, as $`Z_3\cap\{b<R_x\}\subset Z_c`$.
4. *$`W`$ in part 1.* N3's base is $`\{\beta<R,\nu<\nu_1\}`$ and N4's $`\{\nu\ge\nu_1,\rho<R\nu_1\}`$. They are disjoint, and
   on N4's $`\beta=\rho/\nu<R`$; together they are $`\{\beta<R,\rho<R\nu_1\}`$.
   - The only tube met is that around $`(2,3)`$ (item 2). N3's condition $`|u_3+\nu|\ge\tilde R`$ is "outside it".
   - Over N4's base $`s_2\ge\nu_1/\tilde R\ge1.4`$, and the whole keyhole is outside the tube: the lips have
     $`|\alpha-\alpha_2|\ge1.4r_t`$, and the circle at least $`(1.4-\tfrac13)r_t`$.
5. *$`W`$ in part 2.* Three disjoint regions:
   - $`P\le A_1`$, $`b<R_x`$, $`\alpha\le A_3b`$. This is F4 where $`c<c_1`$ and F3's $`b`$-chart where $`c\ge c_1`$. In the second,
     $`Z_3`$ is not met, and $`|U+P|\ge R_Y`$ is "outside the tube around $`(2,3)`$".
   - $`P>A_1`$, $`\lambda<R_x`$, $`\alpha\le A_3\lambda`$: F3's $`\lambda`$-chart. No tube is met: $`s_2=P/R_Y>1.4`$, and
     $`c\ge c_1`$, since $`c<c_1`$ forces $`P<A_1`$.
   - $`\alpha<R_x`$, with $`\alpha>A_3b`$ if $`P\le A_1`$ and $`\alpha>A_3\lambda`$ if $`P>A_1`$: F3's $`\alpha`$-chart. The table's
     $`\tau\le A_1b''`$ is $`P\le A_1`$, because $`\tau/b''=P`$. It is outside the tubes: for $`P\le A_1`$,
     $`\alpha-\alpha_2>A_3b`$ and $`Y_2\ge A_3-A_1\ge Y_{\max}>R_Y`$; for $`P>A_1`$ as in the $`\lambda`$-chart.

   The keyhole's circle lies in the first two. There $`|\alpha/b|\le A_1+r_0(1+A_1)\le A_1+R_Y/5<A_3`$, resp.
   $`|\alpha/\lambda|\le1+r_0(1+1/A_1)<A_3`$.
6. *Part 2 lies in $`b<R_b`$, so it misses part 1 and M2.* On the $`\lambda`$-chart $`b=\lambda/P<R_x/A_1`$. On the
   $`\alpha`$-chart $`b<R_x/A_3`$, resp. $`b=\lambda/P<R_x/(A_1A_3)`$. Part 1 lies in $`\beta<R`$, and $`R+R_b<1`$.
7. *The rest of $`W`$.* Over $`R\le\beta\le1-R_b`$ it is all of $`W`$, by items 4 and 6: M2. Over $`\beta<R`$ or $`b<R_b`$ it is
   what parts 1 and 2 leave, which is how X0 is defined. $`\blacksquare`$

*What it uses and what it leaves.*
- It is a statement about sets at real base points. The signs are in *Orientations and signs*, and the kind (b)
  chains (N5, F6, X1, the caps) are not part of the tiling.
- *Membership test* (criteria fixed before it was run). Each row's region was coded from the table's wording. At the
  six certified sets (both edge pieces), 10 million points each, every point of $`K'`$ lies in exactly one row, and no row claims
  a keyhole point inside a tube. (Rerun after review 51: the first version still gave joins around $`(3,4)`$ with $`b<R_x`$ to F4.)
  - Four controls, each breaking one condition ($`R_x<R_b`$, $`c_1<1.4R_Y`$, $`\nu_1<1.4\tilde R`$, $`R+R_b>1`$), were all caught.
  - X0 is coded as a complement, so the test cannot find a gap that X0 fills.

## Lemma K2: the bounds of the rows

**Lemma K2** (accepted by review 51 with changes, made here)**.** Assume (C1) to (C8). Let
$`\sigma=\operatorname{Re}p`$, $`|\operatorname{Re}\eta|\le\eta_0<\tfrac12`$ and $`|\sigma|<1-\eta_0`$. On each row of kind (a0) or
(a1) the density of $`|z^p\Omega_\eta|`$ in the row's coordinates is at most

```math
C\,|a|^{\lambda-1}\,\mathcal M\,|\sin\vartheta|^{2\operatorname{Re}\eta},
```

with $`a`$ the radial coordinate on the closed disc ($`a`$ absent in the rows without one), $`\lambda`$ its exponent, $`\mathcal M`$ as in
the table, and $`C`$ independent of $`\eta`$ and of the point. Each $`\mathcal M`$ has a finite integral over the row's fibre
domain, uniformly in $`\eta`$.

| Rows | Coordinates | $`\mathcal M`$ (exponents: $`\eta`$ stands for $`\operatorname{Re}\eta`$) | Lower bounds from |
| --- | --- | --- | --- |
| N1 | $`y,x`$, with $`\tilde R(1-R/(1-R))\le\lvert y\rvert\le\tilde R/(1-R)`$ | $`\lvert y\rvert^{\eta-1}\lvert1-x\rvert^\eta`$, $`\lvert x\rvert=1`$ | Lemma T4 part 1 (near) |
| M0, E0 ($`a=y`$, resp. $`Y`$; $`\lambda=\eta`$) | $`\beta`$ (resp. $`b`$), $`x`$ | $`\lvert1-x\rvert^\eta`$, $`\lvert x\rvert=1`$ | A″; A″ part 3 for E0 |
| Arcs of N2, M1, F1, F5b, E1 | $`\tau,x`$ | $`\lvert1-x\rvert^\eta`$, $`\lvert x\rvert\ge0.4`$ | the same |
| Joins of N2, M1, F1, E1 | $`\varphi,s`$ | $`s^\eta\lvert x\rvert^{-1-\sigma}`$, $`x=1-se^{-i\varphi}`$ | the same (they use only $`\lvert x\rvert\le1`$) |
| N3 | $`\nu,u=u_3`$ | $`\nu^\eta\lvert u\rvert^{-1-\sigma}(1+\lvert u\rvert)^{\sigma-3}`$ | Lemma Q″ part 2 |
| N4 | $`n,u=u_3`$ | $`\lvert u\rvert^{-1-\sigma}(1+\lvert u\rvert)^{\sigma-1}`$ | Lemma Q″ part 2 |
| F3, $`b`$-chart | $`P,U`$ | $`P^\eta\lvert U\rvert^{-1-\sigma}`$ | Lemma Q; item 4 on the sweep |
| F3, $`\lambda`$-chart | $`q,V`$ | $`q^{\eta-\sigma}\lvert V\rvert^{-1-\sigma}`$ | Lemma Q |
| F3, $`\alpha`$-chart | $`b'',\tau`$ | $`b''^{\,\eta-\sigma}\tau^\eta`$ | Lemma Q″ part 1 |
| F4 | $`c,x`$ | $`c^{\eta-1}`$ on a fibre of length $`O(c)`$ | Lemma Q′; step 4 |
| M2 | $`\beta,\delta,u`$ | $`\delta^\eta\lvert u\rvert^{-1-\sigma}(1+\delta+\lvert u\rvert)^{\sigma-3}`$ | items 2, 3 |
| X0, $`b<R_b`$ | $`\beta,\delta,u`$ | $`b^{\eta-\sigma}\delta^\eta\lvert u\rvert^{-1-\sigma}(1+\delta+\lvert u\rvert)^{\sigma-3}`$ | items 2, 3 |
| X0, $`\beta<R`$ | $`\beta,\delta,u`$ | $`\beta^{\eta-1}\delta^{\eta-2}\lvert u\rvert^{-1-\sigma}(1+\beta\delta+\lvert u\rvert)^{\sigma-1}`$ | items 2, 3 |

In M2 and X0, $`\delta=\alpha_3-\alpha_2=\rho/(b\beta)`$ and $`u=\alpha-\alpha_3`$. In F4, F5b and E1 (and E0) the transverse angle is
$`\vartheta'`$, the angle about $`v_*`$.

*The corner rows N0, F0 and F5* have two radial coordinates and are not in the table. Their density is at most
$`C\,|a_1|^{\lambda_1-1}|a_2|^{\eta-1}|1-x|^\eta|\sin\vartheta|^{2\operatorname{Re}\eta}`$ on the closed bidisc (Lemma T4 part 1; the angle is
$`\vartheta'`$ in F5). That is what the tori need, where both moduli are fixed. It is also integrable on the real rectangle for $`\eta>0`$,
which is what step 6 uses. ($`K'`$ inside a tube is the chord and needs its own bound, $`Cd^{\eta-1}`$, given in the last list;
review 51b corrected this sentence.) Step 6 leaves the tori and chains of kind (b). (The first version put $`|y|^{\eta-1}`$ into $`\mathcal M`$ for these rows and for M0 and E0. Its
integral is $`R_y^\eta/\eta`$, not uniform in $`\eta`$; and in M0 and E0 it counted the radial power twice. Review 51.)

*Proof.*
1. *Only lower bounds are needed.* In every chart the density is a constant times

   ```math
   |\rho|^{\operatorname{Re}\eta}\,|x_{02}^2x_{04}^2|^{\sigma-1}\,|x_{01}^2x_{03}^2|^{-1-\sigma}\,|J|\;e^{-\operatorname{Im}p\operatorname{Im}L},
   ```

   with $`J`$ the Jacobian. Since $`|\sigma|<1`$, both exponents are negative, so an upper bound needs only lower bounds for
   the four propagators. The last factor is bounded, since $`\operatorname{Im}L`$ is (item 5); for real $`p`$ it is 1. For complex
   $`\eta`$ the phase of $`a^{\lambda-1}`$ is bounded on the slit disc.
2. *M2 and X0: the density.* At a real base point $`x_{02}^2=-\beta(\delta+u)`$, $`x_{01}^2=-\beta(1+\delta+u)`$, $`x_{03}^2=bu`$ and
   $`x_{04}^2=-Tr`$, with

   ```math
   Tr=T\hat r+(T+\beta)u,\qquad T\hat r=Tb+(T+1)\beta\delta-2\sqrt{T(T+1)\beta b\delta}\,\cos\vartheta\ \ge\ \big(\sqrt{(T+1)\beta\delta}-\sqrt{Tb}\big)^2 .
   ```

   Here $`\hat r`$ is $`r`$ at $`u=0`$. So the density in $`(\beta,\delta,u)`$ is a constant times

   ```math
   D=\beta^{\eta-1}b^{\eta-\sigma}\delta^\eta\,|u|^{-1-\sigma}|\delta+u|^{\sigma-1}|1+\delta+u|^{-1-\sigma}|r|^{\sigma-1}.
   ```

   Outside the tubes, on the lips, $`Tr=(T+\beta)(\alpha-\alpha_4)\ge(T+\beta)bR_Y`$ and $`\delta+u=\alpha-\alpha_2\ge r_t`$. On the
   circle $`|u|`$ is at most a quarter of the distance to each other zero (the quarter claim, Proposition P′'s
   checks), so $`|\delta+u|\ge\tfrac34\delta`$, $`|1+\delta+u|\ge\tfrac34(1+\delta)`$ and $`|r|\ge\tfrac34\hat r`$.
3. *M2 and X0: the bounds.*
   - *M2.* $`\beta`$ and $`b`$ are bounded below. $`|\delta+u|`$ and $`|r|`$ are bounded below by the tubes. For large $`\delta`$,
     $`\hat r\ge C^{-1}\delta`$, and $`r=\hat r+(T+\beta)u/T`$ on the lips. So $`|r|\ge C^{-1}(1+\delta+|u|)`$, and
     $`|\delta+u|\ge C^{-1}(1+\delta+|u|)`$. Hence $`\mathcal M`$.
   - *X0 with $`b<R_b`$.* Here $`P=\delta/b`$ and $`\lambda=\delta`$. A point of $`W`$ outside the three charts of part 2 has either
     $`\delta\ge R_x`$, or it lies on the lips with $`\alpha\ge R_x`$ and $`\alpha>A_3b`$ (if $`P\le A_1`$) or $`\alpha>A_3\delta`$ (if $`P>A_1`$).
     - In the second case $`\beta\delta<\alpha A_1/A_3`$, so $`u=\alpha-\beta\delta>(1-A_1/A_3)\alpha\ge(1-A_1/A_3)R_x`$. Also
       $`\delta<(A_1/A_3)\alpha`$, so $`u\ge C^{-1}(\delta+u)`$ and $`r\ge u\ge C^{-1}(1+\delta+u)`$.
     - In the first, if $`P>A_1`$, Lemma M's third condition gives $`\sqrt{\beta P}\ge\sqrt{(1-R_x)A_1}>k+\sqrt{c_1}`$, so

       ```math
       \hat r\ge\tfrac{T+1}T\,\beta\delta\Big(1-\frac k{k+\sqrt{c_1}}\Big)^2\ge C^{-1}\delta .
       ```

       If $`P\le A_1`$ then $`\delta\le A_1b`$, and the point is on the lips with $`\alpha\ge\max(R_x,A_3b)`$: the second case.
     - So $`|\delta+u|`$, $`|1+\delta+u|`$ and $`|r|`$ are all at least $`C^{-1}(1+\delta+|u|)`$, with $`C`$ independent of $`b`$.
   - *X0 with $`\beta<R`$.* The complement of N3 and N4 is $`\rho\ge R\nu_1`$ (Lemma K1, item 4), so $`w:=\beta\delta=\rho/b\ge R\nu_1`$.
     Then $`|\delta+u|^{\sigma-1}|1+\delta+u|^{-1-\sigma}\le C\delta^{-2}`$. Outside the tube around $`(3,4)`$ $`r\ge(1-R)R_Y`$ on the lips, $`|r|\ge\tfrac34\hat r`$ on the circle, and
     $`T\hat r\ge(\sqrt{(T+1)w}-\sqrt{Tb})^2`$ grows like $`w`$. So $`|r|\ge C^{-1}(1+w+|u|)`$.
     - The decay in $`u`$ at fixed $`w`$ is only $`|u|^{-2}`$ until $`|u|\sim w/\beta`$. Proposition R part 3's table gave
       $`u_3^{-4}`$ here, which was wrong (review 50; corrected in the repository).
   - *The integrals.* The circle's radius in the $`\alpha`$ line lies between a constant $`r_*>0`$ and a quarter of the
     distance to the next zero. For $`m\ge1`$ and $`A\ge A_*>0`$,

     ```math
     \int_{r_*}^\infty u^{-1-\sigma}(A+u)^{\sigma-m}\,du\le C\,A^{\max(\sigma,0)-m}\,(1+\log(1+A)),
     ```

     uniformly near $`\sigma=0`$, and the circle contributes no more. For $`\sigma<0`$ the lips may start at 0, with a constant of order
     $`1/|\sigma|`$; uniformly through $`\sigma=0`$ the circle must be kept, as Table K does. What remains is
     - M2: $`\int_0^\infty\delta^{\eta}(1+\delta)^{\max(\sigma,0)-3}(1+\log(1+\delta))\,d\delta`$;
     - X0, $`b<R_b`$: $`\int_0^{R_b}b^{\eta-\sigma}db`$ times the same, and on the lips with $`\delta<R_x`$ the factor
       $`\int^\infty u^{-4}du`$ from a positive lower limit;
     - X0, $`\beta<R`$: with $`d\delta=dw/\beta`$ the powers of $`\beta`$ cancel, and
       $`\int_0^Rd\beta\int_{R\nu_1}^\infty w^{\eta-2}(1+w)^{\max(\sigma,0)-1}(1+\log(1+w))\,dw`$ is left.

     All are finite, uniformly for $`|\operatorname{Re}\eta|\le\eta_0`$, since $`\sigma<1-\eta_0`$. Lemma S′ is not used.
4. *The rows with a radial coordinate.*
   - *N3, N4.* In N3, $`x_{02}^2=-\beta(u+\nu)/(1-\beta)`$, $`x_{01}^2=-\beta(u+\nu+1-\beta)/(1-\beta)`$, $`x_{03}^2=u`$ and
     $`|J|=|\beta/(1-\beta)|`$; the powers of $`\beta`$ add up to $`\eta-1`$. In N4 the same with $`\beta=n\rho`$, where $`u+\nu`$
     becomes $`nu+1`$, so no decay in $`u`$ is left from $`x_{01}^2`$ and $`x_{02}^2`$ uniformly in $`n`$. $`x_{04}^2`$ is bounded below by
     Lemma Q″ part 2.
   - *F3, $`b`$-chart.* $`x_{02}^2=-b(1-b)(U+P)`$, $`x_{01}^2=-(1-b)(1+b(U+P))`$, $`x_{03}^2=b^2U`$,
     $`x_{04}^2=-(T+1-b)\,b\,(U+c(b))`$ and $`|J|=|b^3(1-b)|`$, with powers of $`b`$ adding up to $`2\eta-1`$.
     - $`|U+P|\ge R_Y`$ outside the tube, and $`|b(U+P)|\le R_x(A_3+R_xA_1)\le q<1`$ by (C6).
     - $`|U+c(b)|\ge\tfrac12|c(b)|`$ on the circle and on the lips, and $`|c(b)|\ge4r_0`$ (Lemma Q).
   - *F3, $`\lambda`$-chart.* $`x_{02}^2=-\lambda(1-b)(V+1)`$, $`x_{01}^2=-(1-b)(1+\lambda(V+1))`$, $`x_{03}^2=q\lambda^2V`$,
     $`x_{04}^2=-(T+1-b)\lambda(V+qc(b))`$ and $`|J|=|q\lambda^3(1-b)|`$. By Lemma Q,
     $`q|c(b)|\ge\theta_T(\sqrt{1-R_x}-k\sqrt q)^2`$, which is bounded below as $`q\to0`$. Also $`|\lambda(V+1)|\le R_x(A_3+R_x/A_1)\le R_x(A_3+R_xA_1)<1`$,
     since $`A_1\ge1`$.
   - *F3, $`\alpha`$-chart.* Lemma Q″ part 1 bounds $`x_{02}^2/\alpha`$, $`x_{01}^2`$, $`x_{03}^2/(b''\alpha^2)`$ and $`x_{04}^2/\alpha`$ below.
     $`|J|=|b''\alpha^3(1-b)|`$.
   - *Lemma M's sweep in the $`b`$-chart.* The cut-off $`\chi`$ lives on $`c_1\le c_0\le(1+\epsilon)c_1`$, with $`\epsilon>0`$ small, depending on the
     radii. The bounds below are strict at $`c_0=c_1`$ and continuous in $`c_0`$, so they hold for some $`\epsilon`$. (At 1.02 in place of
     $`1+\epsilon`$ some of them can fail at other admissible radii; review 51.) The Jacobian of the sweep contains $`\nabla\chi`$
     and is bounded for a fixed $`\chi`$; only $`C`$ depends on it. The base point is
     $`v=(1-\chi)v_0+\chi\phi_b(v_0)`$, and $`P=v\cdot v`$ is complex.
     - $`\operatorname{Re}\phi_b\cdot\phi_b\ge c_1/2+R_Y`$ (Lemma Q′ item 1, by continuity just above $`c_1`$).
     - $`v_0\cdot\phi_b=\big(kv_{0,1}(1-s)+sP_0\big)/\sqrt{1-b}`$, with $`\operatorname{Re}(s/\sqrt{1-b})\ge0.94`$ and
       $`|1-s|/|\sqrt{1-b}|\le0.0542`$. Lemma M's fourth condition gives $`\sqrt{c_1}<0.586k`$, so $`\sqrt{P_0}\ge0.41k`$, and
       $`\operatorname{Re}v_0\cdot\phi_b\ge\sqrt{P_0}(0.94\sqrt{P_0}-0.0542k)>0`$.
     - So $`\operatorname{Re}P\ge(1-\chi)^2P_0+\chi^2(c_1/2+R_Y)\ge\tfrac12(c_1/2+R_Y)\ge1.1R_Y`$, using $`P_0>c_1/2+R_Y`$ and
       $`c_1\ge2.4R_Y`$. As $`\operatorname{Re}U\ge0`$ on the lips and $`|U|\le R_Y/5`$ on the circle, $`|U+P|\ge0.9R_Y`$.
     - $`|\phi_b|^2\le(k+|s|\sqrt{c_0})^2/(1-R_x)`$ in the Hermitian norm, which is below $`\bar P`$ at $`c_0=c_1`$, and $`|v_0|^2=P_0\le\bar P`$. So
       $`|v|^2\le\bar P`$ (up to the factor that the continuity in $`c_0`$ allows), $`|P|\le\bar P`$ and $`|b(U+P)|\le q<1`$. The other factors are as above. The transverse factor
       $`m^{2\eta}`$ changes by $`(1-\chi+\chi s/\sqrt{1-b})^{2\eta}`$, which is bounded and does not vanish.
   - *The rows in the tubes.* In $`(a,y,x)`$, with $`x_{03}^2`$ proportional to $`yx`$ and $`x_{02}^2`$ (at corner 2 and along
     $`(3,4)`$: $`x_{04}^2`$) to $`y`$, the powers of $`y`$ add up to $`\eta-1`$. The other two propagators are bounded below by the
     cited bounds, which use only $`|x|\le1`$ and $`|1-x|\le2`$. On $`H`$, $`|x|\ge0.4`$.
     - On the joins $`|y|`$ is fixed, $`1-x=se^{-i\varphi}`$ and $`|x|`$ vanishes only at $`(s,\varphi)=(1,0)`$, where
       $`|x|^{-1-\sigma}`$ is integrable in two dimensions. The listed chain stays at $`|x|\ge r_\alpha/r_t`$ or more there.
     - E0 and E1 reach $`b=1`$, that is $`\beta=0`$. (C4) gives $`\delta'_b(R_Y)<1`$ on the closed interval $`[R_b,1]`$, so nothing
       vanishes at that end and the density is bounded in $`b`$.
5. *The phase.* $`\operatorname{Im}L`$ is bounded on every row:
   - in the tube rows $`|\operatorname{Im}L|\le\pi+\bar\Delta`$ (Lemma T4), and for M0, E0 and the arcs by A″'s arguments; in N3 and
     N4 by $`\pi+\operatorname{Arg}_B`$, in the $`\alpha`$-chart by $`\pi+\operatorname{Arg}_A`$ (Lemma Q″);
   - in F4, $`L=\log(-1/x)`$ plus the logarithm that Lemma Q′ item 4 bounds. The first gives at most $`\pi`$ on $`H`$, on the arcs and on
     the real lips. On the lips moved with complex $`b`$ it gives at most $`\pi+|\arg x|`$, with

     ```math
     |\arg x|\le\arcsin\frac{\varepsilon(c_1)}{\min\big(Y_{\max},\,A_3-(k+\sqrt{c_1})^2-\varepsilon(c_1)\big)-c_1},
     ```

     when the argument is below 1, and $`|\arg x|\le\tfrac\pi2`$ in any case, since $`x=1-c/Y`$ with $`|\operatorname{Im}Y|\le\varepsilon(c_1)`$ and
     $`\operatorname{Re}Y>c`$. (Conditions (C1)–(C8) alone do not make the argument small: with $`Y_{\max}=0.0505`$ the set of $`T=1.7`$
     meets them and the argument is 17.2; review 51b. For $`z^p`$ only boundedness is needed.) It is at most 0.025 at the six certified
     sets, and the total beyond $`\pi`$ is at most 2.01 (omitted in the first version; review 51);
   - on M2 and X0 by $`\pi`$: it is $`\pm\pi`$ on the lips, and on the circle it is monotone in $`\arg u`$, since each of the
     other three factors turns at most a third as fast as $`u`$;
   - in the $`b`$- and $`\lambda`$-charts (open before this lemma), with $`q`$ as in Lemma Q′,

     ```math
     |\operatorname{Im}L|\le\pi+\arccos0.6+\arcsin\tfrac{R_x}{T+1}+\arcsin q+\arcsin\tfrac{R_xA_1}{A_3}+\arcsin\tfrac{R_xA_1}{A_3-A_1}+\epsilon_s .
     ```

     The terms are the arguments of $`U+c(b)`$ (Lemma Q), $`T+1-b`$, $`1+b(U+P)`$, and $`U+P`$ and $`U`$ on the moved ends.
     $`\epsilon_s`$ is 0 off the sweep. On it, it bounds $`\arg P`$: $`\epsilon_s=\arcsin\big(e_v(2\kappa_1+e_v)/\kappa_1^2\big)`$ with
     $`\kappa_1=k-\sqrt{c_1}`$ and $`e_v=0.542R_x\big(k+(1+\tfrac1{T+1})\sqrt{c_1}\big)\ge|v-v_0|`$. On the circle $`\operatorname{Im}L`$ is monotone in
     $`\arg U`$ as before, so its extremes are on the lips. At the certified sets the sum beyond $`\pi`$ is at most 1.70, 1.72
     and 1.76 ($`T=0.6`$, 1.7, 4), so $`|\operatorname{Im}L|<2\pi`$. With the two sets of radii of the range $`\tfrac14\le T\le4`$ it is at most 1.80 (1.792 at $`T=1`$ on 8 000 values; an enclosure in Arb by review 57 gives 1.797), so $`|\operatorname{Im}L|<2\pi`$ there too. $`\blacksquare`$

*Checks of Lemma K2* (criteria registered before each run), at the three certified sets.
- *M2 and X0.* The formula for $`D`$ against the propagators; the inequalities of item 3, with no violation in 1.2 to 5.3
  million points each; and the ratio of $`D`$ to its majorant, which stays bounded down to $`10^{-12}`$ and up to $`10^{12}`$.
  - One control did not fail as registered: for M2 the largest ratio sits next to the tubes and hid the growth at
    infinity. An amended test, decade by decade, passes, and its control grows by a factor of at least 293.
- *N3, N4 and the three charts of F3* at complex radial values, twelve ends, decade by decade. The first run failed. The script
  took the wrong branch of $`\sqrt\rho`$ for $`\operatorname{Re}b<0`$, and one control was sampled too thinly. The diagnosis was
  written down before the rerun and confirmed: all 404 offending points had $`\operatorname{Re}b<0`$. The rerun passes, with
  unchanged criteria: growth at most 1.07, and at least 215 for every control.
- *The sweep and the phase bound*, 2.25 million points per set: no violation. The largest $`|\operatorname{Im}L|-\pi`$ found is 0.58,
  against 1.76, so the bound is not sharp (review 51's local search reaches 0.61). The control with $`c_1=0.9k^2`$ violates the
  bounds on $`\operatorname{Re}P`$ and $`|U+P|`$, as required. It does not violate the phase bound, and no run has a control that does, so
  that bound rests on its proof. (An earlier version said that the control violated it.)
- *At the second edge piece's sets* ($`T'=1/1.7`$, $`1/0.6`$, $`\tfrac14`$), the same tests with unchanged criteria: no violation of an
  inequality, a growth of at most 1.14 in the tests that passed, and $`|\operatorname{Im}L|\le\pi+1.70`$.
  - One test failed, M2 as $`u\to0`$: at $`T'=\tfrac14`$ and at $`T'=\tfrac53`$ (last decade over fifth 1.56 there, limit 1.5). The clause that
    failed is the script's; the registered text compares with the largest earlier decade, and the run meets that. It is
    kept as a failure. (An earlier version of this text named $`T'=\tfrac14`$ only.)
  - *Diagnosis.* Each decade draws its own points and the maximum sits in a thin layer next to the tubes. The explanation was
    written down before it was tested. With three other seeds the failure is gone at $`\tfrac53`$ and recurs at $`\tfrac14`$ for two. With the same base points
    in every decade the last decade is within 0.03 per cent of the fifth at all six pairs.
  - *What settles it.* Review 51b computed the supremum over the other variables at fixed $`u`$ without random points: it is constant to 0.03 per
    cent as $`u\to0`$, at all six pairs and ten $`(\sigma,\eta)`$ (floating point, not certified). The sampled maxima are between 0.5 and 84 per cent of
    it, so the earlier passes of this test at $`T=0.6`$, 1.7 and 4 carry little weight either. The supremum is the evidence.
- *Review 51* re-derived every inequality and tested the densities of all rows from the propagators (relative $`10^{-36}`$), the
  M2 and X0 majorants over 14 decades with its own controls, the phase by continuation, F4's phase and the tube rows.
- Not tested in these runs: F4 and the rows in the tubes. Reviews 48, 50 and 51 did.
- Two of the registered tests are weaker than they look (review 51): C1's tolerance is at least $`5\times10^{-11}`$, not the registered
  $`10^{-12}`$; and C2 cannot fail, since it repeats the definition of "outside the tube". It supplies the largest of the counts above.

## Orientations and signs

This section was written after run 48b and corrected after review 49 and a separate self-check (review 50 confirmed every sign in the table by exact Jacobians). The
fibre details are read from the run's code, which registered only "coordinates in Table K's order".
- *Conventions.*
  - $`\Omega_\eta`$ is written in the order $`(\alpha,\rho,\beta)`$, then the transverse angle, and $`\Sigma`$ is oriented by
    $`\alpha`$, $`\rho`$, $`\beta`$ increasing (GATE_6_GLOBAL, "The sign relative to example 36").
  - A chain of Table K is written as a product, the radial coordinate first and then the fibre. Its orientation as
    written need not be that of $`\Sigma`$; the sign below corrects it.
  - Boundaries follow $`\partial(A\times B)=\partial A\times B+(-1)^{\dim A}A\times\partial B`$.
  - $`(0,R]`$ runs from 0 to $`R`$. $`S_R`$ runs counterclockwise from $`R`$ back to $`R`$. $`D_R`$ is the slit disc with the
    complex orientation, so $`\partial D_R=S_R-(e^{2\pi i\lambda}-1)(0,R]`$ (Lemma T2).
  - So the last terms of steps 4 and 5 carry $`+`$, and step 6's signs agree with Lemma T4 part 2. Review 49
    re-derived all three.
- *The sign of each chain as written, relative to $`\Sigma`$* (exact Jacobians of $`(\alpha,\rho,\beta)`$):

  | Sign | Rows, with the order of coordinates |
  | --- | --- |
  | $`+1`$ | N0, N1, N2, M0, M1 in $`(\beta,y,x)`$; N4 in $`(\rho,n,u_3)`$; F3's $`b`$-chart in $`(b,P,U)`$; F3's $`\alpha`$-chart in $`(\alpha,b'',\tau)`$ |
  | $`-1`$ | N3 in $`(\beta,\nu,u_3)`$; M2, X0 in $`(\beta,\rho,\alpha)`$; F3's $`\lambda`$-chart in $`(\lambda,q,V)`$; F0, F1, F5, F5b, E0, E1 in $`(b,Y,x)`$; F4 in $`(b,c,x)`$ |

  Here $`x`$ runs clockwise, against the direction of the real $`\alpha`$ line, and $`u_3,U,V,\alpha`$ run along it. ($`\tau=\tilde\rho/(\alpha b)`$ runs against it; the sign of the $`\alpha`$-chart is for
  $`\alpha,b'',\tau`$ all increasing.) A far
  tube row has $`-1`$ because $`b`$ increases as $`\beta`$ decreases. This agrees with GATE_6_GLOBAL, where the far tori
  enter with $`b`$ clockwise. An earlier draft gave every row multiplicity 1, which was wrong. The run is not
  affected: its code carries each sign, and the comparison with the edge piece fixes it.
- *The second edge piece, $`-T<\beta<0`$.* The same table holds in Lemma O's relabelled coordinates
  $`(\alpha',\rho',\beta')`$. There $`\alpha`$ and $`\beta`$ both reverse, the transverse plane keeps its orientation, and
  the Jacobian of $`(\alpha,\kappa,\nu,\beta)\to(\alpha',\kappa',\nu',\beta')`$ is $`+T^{-2}`$ (checked exactly from the
  invariants). So $`\Sigma`$ is oriented by $`\alpha'`$, $`\rho'`$, $`\beta'`$ increasing as well.
- *The fibres.*
  - $`\ell`$: the unit circle of $`x`$ from 1 clockwise back to 1. $`H`$ in the run: the circle through 1 with centre 0.3,
    clockwise. The real $`\alpha`$ line is $`H`$ run counterclockwise (A″ part 1, A‴ item 1). In the order
    $`(\alpha,\rho,\beta)`$ the pulled-back form is $`-a^{\lambda-1}(\cdots)\,y^{\eta-1}\,\mathrm{dens}`$ at a near end. In the order
    $`(\rho,\alpha)`$ both the sign and the direction of the loop change.
  - Arcs B: $`(\tau,x)\mapsto(re^{i\tau},x)`$, $`\tau`$ from 0 to $`-\arg(1-x)`$, $`x`$ on $`H`$, in the order of $`(y,x)`$.
  - Joins J, on $`y=re^{i\varphi}`$, $`x=1-se^{-i\varphi}`$, with $`\varphi`$ counterclockwise about $`\alpha_c`$, which is along the
    $`\alpha`$ line, and $`s`$ increasing. "$`x`$ clockwise" has no meaning on them; the order of coordinates is (radial,
    $`\varphi`$, $`s`$), with sign $`+1`$ for N2 and M1 and $`-1`$ for F1 and E1 (review 50). In the run,
    $`\varphi\in(-\varphi_c,0)\cup(0,\varphi_c)`$ for $`s<1`$, and $`(-\varphi_c,\varphi_c)`$ for $`1\le s<1.4`$, with
    $`\cos\varphi_c=s/1.4`$. In the chain listed here they stop at R's circle when $`|s-1|\le r_\alpha/r_t`$.
  - N3, N4: R′'s keyhole in $`u_3`$, in along the upper lip, round the circle and out along the lower lip. The
    run computes it as $`-2i\sin(\pi p)`$ times the bracket "lower lip, minus $`(1-e^{2\pi ip})^{-1}`$ times the circle run
    clockwise", with $`|z|^p`$ on the lower lip. Since $`-2i\sin\pi p=e^{-i\pi p}(1-e^{2\pi ip})`$, this is the keyhole with the
    branch $`e^{-i\pi p}|z|^p`$ on the lower lip. For $`p<0`$ the circle is shrunk to 0. The run's circle has radius
    $`\tilde R/4`$, not $`r_0`$; the bracket does not depend on it (Proposition R′).
  - F3: the $`b`$- and $`\lambda`$-charts on the keyholes in $`U`$ and $`V`$, with circles $`r_0(1+P)`$ and $`r_0(1+q)`$, in the same
    normalisation, with the factor $`2iT\sin\pi p`$. The $`\alpha`$-chart has lips only.
  - M2, X0: the real $`\alpha`$ line with $`-i0`$. Beyond a cut, the lower lip minus the upper.
- *What run 48b fixes, post hoc.*
  - Changing the sign of any one row changes $`S`$ by at least $`3.7\times10^{-4}`$ of $`|E|`$. Review 49 checked every set of
    rows: apart from unions of arc and join pairs, each change moves $`S`$ by at least $`1.4\times10^{-4}`$ of $`|E|`$. The
    deviation found is at most $`2.2\times10^{-9}`$.
  - What is fixed is the signed value of each row in the code. For a join row and its keyhole neighbour these are not the values of
    the listed rows, only their sum is (step 4). That the chains written here are those of the code
    is a reading, and it was wrong twice before this version.
  - The test cannot see an arc row and its join row changed together, since B + J integrates to at most
    $`6.5\times10^{-10}`$ of $`|E|`$ per pair. Most of that residue is quadrature: the join rule stops at
    $`|1-s|=10^{-14}`$, which drops about $`(10^{-14})^{1-p}`$ (review 49).
  - Nor can it see the signs of chains of kind (b), whose integrals vanish.

## Lemma K3 (the chains of kind (b))

In Proposition CH, $`R^\sharp`$ is what remains of $`\pi_*\Sigma`$ after steps 1 and 3 to 6. Every chain in it that is not of kind (a1) or (a0) is on the list below, with the sign given there, and every holomorphic form of top degree vanishes on it. $`\epsilon`$ is the row's sign (*Orientations and signs*) and $`c_\lambda=(e^{2\pi i\lambda}-1)^{-1}`$.

*Where the signs come from.* Five identities generate everything.
1. $`\text{chord}=(0,r]\times\ell+B+[r]\times\mathrm{Reg}+\partial Z_3`$, with $`\partial\mathrm{Reg}=H-\ell`$ (step 3).
2. $`(0,R]\times C=c_\lambda S_R\times C+c_\lambda D_R\times\partial C-\partial(c_\lambda D_R\times C)`$ (step 4). For a fibre domain that is a product of two intervals,
   $`\partial(I_1\times I_2)=[1]\times I_2-[0]\times I_2-I_1\times[1]+I_1\times[0]`$, where $`[1]`$, $`[0]`$ are the upper and the lower end. A path takes the place of $`I_2`$ with $`[1]`$ its end and $`[0]`$ its start.
3. $`I\times(0,r]\times\ell=c_\eta I\times S_r\times\ell-c_\eta[b]\times D_r\times\ell+c_\eta[a]\times D_r\times\ell+\partial(c_\eta I\times D_r\times\ell)`$, $`I=[a,b]`$ (step 5).
4. Step 6's identity, with bounding chain $`-c_{\lambda_1}D_{R_1}\times(0,R_2]\times\ell+c_{\lambda_1}c_{\lambda_2}S_{R_1}\times D_{R_2}\times\ell`$.
5. *Fibrewise changes over a real base.* If $`F-F'=\partial Z`$ in the fibres over a real base piece $`B`$, then with the fibre written first, $`F\times B=F'\times B+\partial(Z\times B)-Z\times\partial B`$ for a 2-chain $`Z`$.
   With one base coordinate written first, as in the rows, $`I\times F=I\times F'-\partial(I\times Z)+[1]\times Z-[0]\times Z`$. The second form holds for a $`Z`$ of any dimension.

They hold identically (checked in a formal algebra of chains; flipping any one sign breaks each). So the signs of the chains of kind (b) are not independent data. An error in one of them would make Proposition CH false as an identity of chains.
It would not change the integrals derived from it, because the form vanishes on these chains.

| From | Chains | Sign | Why the complex span is at most 3 in $`Z`$ (dimension 4) |
| --- | --- | --- | --- |
| 1 | caps $`[r_t]\times\mathrm{Reg}`$: around (2,3), near, middle and far; around (3,4), at corner 2 and along the edge. In a row with a radial circle: $`c_\lambda S_R\times`$ cap and $`c_\lambda D_R\times\partial`$cap | $`\epsilon`$ | one for the radial variable ($`r_t`$ is constant or $`\tilde R/(1-\beta)`$), one for $`x`$, one for the angle |
| 2 | $`c_\lambda D_R\times\Gamma`$ for every face $`\Gamma`$ of the row's fibre domain $`C`$: the table below | $`\epsilon`$ times the sign there | one for the radial variable (each face moves holomorphically with it), at most two for $`\Gamma`$ |
| 3 | M0: $`[1-R_b]\times D\times\ell`$, $`[R]\times D\times\ell`$. E0: $`[b\to1]\times D\times\ell`$, $`[R_b]\times D\times\ell`$ | $`-\epsilon c_\eta`$ (upper), $`+\epsilon c_\eta`$ (lower) | the base coordinate is fixed: $`y`$, $`x`$, angle |
| 4 | N0, F0, F5: $`[R_1]\times D_{R_2}\times\ell`$, $`D_{R_1}\times[R_2]\times\ell`$ | $`-\epsilon c_{\lambda_2}`$, $`+\epsilon c_{\lambda_1}`$ | one coordinate fixed at a real value |
| 5, with $`Z_3`$ | $`[\beta_*]\times Z_3`$ at the ends of each tube row's range. Around (2,3): $`\beta=R`$ (upper end of the near rows, with the near radius), $`\beta=R`$ and $`\beta=1-R_b`$ (lower and upper end of the middle rows), $`b=R_b`$ (upper end of the far rows). Around (3,4): $`b=R_b`$ (upper end of the corner rows, lower end of E0, E1), $`b\to1`$ (upper end of E0, E1). The ends $`\beta\to0`$ and $`b\to0`$ are at infinity | $`+\epsilon`$ (upper), $`-\epsilon`$ (lower) | $`\beta`$ is fixed at a real value; $`\rho`$ is complex on $`Z_3`$, so this is not case J1 |
| 5, with $`E_b`$ (step 1) | $`V=-\sum_BE_b\times\partial B`$ over the base regions $`B`$ on which the tube radii and the circle's radius are given by one formula: faces over $`\beta=R`$, $`\beta=1-R_b=1-R_x`$ and $`\rho=R\nu_1`$, and over $`\beta=0`$. (Over $`\lambda=R_x`$ and the $`\alpha`$-chart's boundary the two radii agree, so nothing is left there; review 55, $`10^4`$ points each.) | $`-1`$, with the boundary orientation of $`B`$ in the order $`(\rho,\beta)`$, then the angle. Over $`\beta=0`$, a lower end of the second coordinate, $`\partial B`$ contains $`+[\rho\text{-range}]\times[\beta=0]`$, so the chain is $`-E_{0+}\times[\rho\text{-range}]`$, with $`E_{0+}`$ the 2-chain $`E_b`$ at $`\beta=0^+`$ | J1: a real base set of dimension 2 and one complex fibre variable |
| 5, with the homotopy from $`F_b`$ to the $`c`$-chart's fibre | $`-Z_b\times\partial Z_c`$: the pieces $`c=c_1`$, $`b<R_x`$ and $`b=R_x`$, $`c<c_1`$ | $`-1`$, as above | J1 |
| Theorem L | $`F_0`$ | $`+1`$ | $`\beta`$ is constant |

*The faces of the fibre domains* (identity 2), with the row's own order of coordinates, the radial one first. "End of the path" and "start of the path" carry the two branches of the keyhole.

| Row | Fibre coordinates | Faces and their signs in $`\partial C`$ |
| --- | --- | --- |
| N1 | $`y,x`$ | $`\lvert y\rvert=\tilde R/(1-\beta)`$: $`+`$; $`\lvert y\rvert=\tilde R`$: $`-`$ |
| N2, F1, F5b, arcs | $`\tau,x`$ | the end $`\tau=-\arg(1-x)`$: $`+`$; $`\tau=0`$: $`-`$ |
| N2, F1, joins | $`\varphi,s`$ | the ends of $`\varphi`$ at each $`s`$: $`+`$ at the last, $`-`$ at the first. They are the chord's end $`\cos\varphi=s/1.4`$ and the lip ($`\varphi=0`$) or, for $`\lvert s-1\rvert\le r_\alpha/r_t`$, the circle |
| N3 | $`\nu,u_3`$ | $`\nu=\nu_1`$: $`+`$; the ends of the keyhole path where it meets $`\lvert u_3+\nu\rvert=\tilde R`$, on the lips or on the circle: $`-`$ at the end of a path, $`+`$ at its start |
| N4 | $`n,u_3`$ | $`n=1/\nu_1`$: $`+`$; **(A)** $`n\to0`$: $`-`$ |
| F3, $`b`$-chart | $`P,U`$ | $`P=A_1`$ and $`c=c_1`$, as ends of the $`P`$-range at fixed angle: $`+`$ at an upper end, $`-`$ at a lower one; $`\alpha/b=A_3`$ and $`\lvert U+P\rvert=R_Y`$, as ends of the path: $`-`$ at an end, $`+`$ at a start |
| F3, $`\lambda`$-chart | $`q,V`$ | $`q=1/A_1`$: $`+`$; $`\alpha/\lambda=A_3`$: $`-`$ at the end of the path, $`+`$ at its start |
| F3, $`\alpha`$-chart | $`b'',\tau`$ | $`b''=1/A_3`$: $`+`$; $`\tau=A_1b''`$, $`1/(A_1A_3)<b''<1/A_3`$, as a graph over $`b''`$: $`-`$; **(B)** $`\tau=1/A_3`$, $`0<b''<1/(A_1A_3)`$: $`-`$ |
| F4 | $`c,x`$ | $`c=c_1`$: $`+`$; the tube boundary $`\lvert1-x\rvert=c/R_Y`$ and **(C)** the lips' ends at $`\alpha/b=A_3`$, that is $`Y_2=A_3+c-(1-b)P`$: $`-`$ at the end of the path, $`+`$ at its start |

A, B and C were missing from the first version (found by review 54). The signs over $`\beta=0`$ and the pointers from Table K were settled after review 55. $`\lvert1-x\rvert=c/Y_{\max}`$ in F4 is a seam where the loop, the arcs and the lips meet, not a face. On A, $`\beta=0`$ at complex $`\rho\ne0`$, where
$`x_{01}^2=x_{02}^2=-\rho\ne0`$; so it is not at infinity in $`X'`$, and $`\beta`$ is constant on it. B is $`\alpha/\lambda=A_3`$ seen from the $`\alpha`$-chart; the two charts sweep it by different maps, so both copies are listed.
In the $`\alpha`$-chart the domain is $`\{b''<1/A_3,\ \tau\le A_1b''\}\cup\{\tau<1/A_3,\ \tau>A_1b''\}`$; the curve $`\tau=A_1b''`$ bounds it only for $`b''>1/(A_1A_3)`$.

*Proof.* Identities 1 to 5 are applied in steps 1 and 3 to 6 and give the list, once the faces of each $`C`$ are known. Those are read from the inequalities that define the row (Table K, step 4, Lemma K1). The spans are the last column, with Lemma J (case J1 where the
base is real). In $`X'`$ the lift adds one dimension, so the span is at most $`4<5`$. $`\blacksquare`$

*The second edge piece* has the same list in Lemma O's coordinates, the sign over $`\beta=0`$ included. Its radii are those of $`T'=1/T`$, so its values $`\beta_*`$ differ from the first piece's.

*Tests* (criteria registered first).
- *Completeness* (the method is review 54's). In each fibre domain, coded from its inequalities, random rays are followed to the exit. Every exit must be a listed face, a seam between two pieces of the same fibre, or at infinity in $`X'`$. 20 pieces,
  two squares, 1500 rays each. The first run failed because exits at $`x=1`$ were not recognised as being at infinity; the rerun with the registered definition passes (post hoc). Without A, B, C and N1's radii the test fails, as it must.
- *Spans.* A rank test for the first version's list, with one range partly wrong ($`\tau=A_1b''`$ was sampled for $`b''`$ outside the face); review 54 for A, B, C (determinant at most $`7\times10^{-26}`$).

## Lemma K4 (the lifts under one turn of a radial variable)

*Setting.* Let $`r`$ be the radial variable of a row or of its inner stage, on a disc $`|r|\le r_0`$, with the row's other coordinates $`w`$ fixed. Let $`y_\perp=c(w)+\sqrt{\varrho}\,v`$, $`\mu=\varrho\,(1-|v|^2)`$, $`v`$ in the closed unit disc of $`\mathbb R^2`$,
and suppose either
- (i) $`\varrho=r\,h(r,w)`$ with $`h`$ holomorphic and without zeros, and the centre $`c`$ independent of $`r`$; or
- (ii) at fixed values of all the other coordinates, the angle and $`|v|`$ included, the centre and $`\sqrt\varrho=r\,g(r)`$ are holomorphic in $`r`$ on the closed disc, with $`g`$ without zeros. They may depend on $`v`$, and $`v`$ need not run over the whole disc.

Suppose $`z`$ extends holomorphically to the closed disc, in $`\sqrt r`$ and continuously in $`v`$ in case (i), and in $`r`$ at each fixed $`v`$ in case (ii), with no zero or pole there, 0 included.
Then one turn of $`r`$ maps the lifted disc to itself by $`v\to-v`$ in case (i), and returns every lifted point to itself in case (ii); it preserves the orientation; and the coefficient in $`\mathcal L_p`$ is multiplied by $`e^{2\pi i\eta}`$, resp. $`e^{4\pi i\eta}`$. $`z^p`$ adds no factor.

*Proof.* In case (i) $`\sqrt\varrho`$ changes sign under the turn, so $`(e^{2\pi i}r,w,v)`$ and $`(r,w,-v)`$ are the same point of $`X'`$. $`v\to-v`$ is a rotation of the 2-disc. In case (ii) $`\sqrt\varrho`$ and the centre are functions of $`r`$, so each point ($`\nu=\sqrt\varrho\,t`$, $`\mu=\varrho(1-t^2)`$ in the notation of Lemma P) returns to itself.
$`\mu^{\eta-1}d\mu`$ gives the factor stated, and the propagators enter with integer powers.
For $`z^p`$ in case (i) put $`t=\sqrt r`$. The domain $`\{|t|\le\sqrt{r_0}\}\times\{|v|\le1\}`$ is contractible and $`z`$ has no zero or pole on it, so $`L=\log z`$ is a continuous function there.
$`z(-t,-v)=z(t,v)`$, because $`z`$ is a function on $`X'`$. So $`L(-t,-v)-L(t,v)`$ is a constant in $`2\pi i\mathbb Z`$, and it is 0 at $`t=0`$, $`v=0`$. In case (ii) $`z`$ is holomorphic in $`r`$ on a disc and has no zero or pole there, so $`L`$ is a function of $`r`$ on it and returns to itself. $`\blacksquare`$

*The slit disc.* Applied at every radius $`r'\le r_0`$, the lemma glues the two sides of the slit of $`D_{r_0}`$. So $`\partial(\text{lift of }D_{r_0})=\text{lift of }S_{r_0}-(e^{2\pi i\lambda}-1)\,\text{lift of }(0,r_0]`$, with $`\lambda=\eta`$ in case (i) and
$`2\eta`$ in case (ii). This is what steps 4 to 6 use.

*Remarks.* $`r=0`$ is not in $`X'`$ ($`\mu=0`$ there). The argument is about functions on the parameter space, where $`z`$ still makes sense. The whole disc of angles is needed: $`v\to-v`$ does not preserve half of it, so the statement fails for the half range used for reduced chains elsewhere.

*Where it is used.*

| Row, stage | $`r`$ | $`\varrho`$ | Case | $`z`$ without zeros or poles on the closed disc |
| --- | --- | --- | --- | --- |
| N0 to N3, outer; N0, inner | $`\beta`$; $`y`$ | $`\beta(1-\beta)y(1-x)`$, resp. $`\beta\nu`$ in N3 | (i), centre 0 | T′ and Lemma T4 part 1 (near); Lemma Q″ part 2 in N3 |
| N4 | $`\rho`$ | $`\rho`$ | (i), centre 0 | Lemma Q″ part 2 |
| M0, inner | $`y`$ | $`\beta(1-\beta)y(1-x)`$ | (i), centre 0 | A″, $`\delta_\beta(R_y)<1`$ |
| F0, F1, F3, outer | $`b`$, $`\lambda`$, $`\alpha`$ | the square of the radial variable times a function without zeros | (ii), centre 0 | T″, Lemma T4 part 1 (corner 1); Lemmas Q, Q″ part 1 |
| F3, $`b`$-chart on Lemma M's sweep | $`b`$ | $`b^2m^2v_2^2`$, $`m=(1-\chi)\sqrt{1-b}+\chi s`$, $`s=\sqrt{(T+1-b)/(T+1)}`$, at a fixed point $`v`$ of the unswept base (its $`v_0`$ in Lemma K2) with $`v_2\ne0`$ | (ii), centre $`b[\chi k(1-s)+mv_1]`$, which depends on that point through $`\chi`$ and $`v_1`$; $`\operatorname{Re}m>0`$; $`v_2=0`$ is $`\mu=0`$, at infinity in $`X'`$ | Lemma Q; Lemma K2 item 4 |
| The caps of a row with a radial circle, $`\lvert x\rvert\le1`$ | as the row | as the row | as the row | T′ (near); Lemma T4 part 1 |
| F4, F5, F5b, outer | $`b`$ | $`b^2c\,\tfrac{T+1-b}{T+1}`$, $`c=Y(1-x)`$ in the tube | (ii), centre $`bk`$, holomorphic in $`b`$ | Lemma Q′; Lemma T4 part 1 (corner 2) |
| F0, inner | $`Y`$ | $`b^2(1-b)Y(1-x)`$ | (i), centre 0 | as in the outer stage |
| F5, E0, inner | $`Y`$ | $`b^2Y(1-x)\tfrac{T+1-b}{T+1}`$ | (i), centre $`bk`$, which does not depend on $`Y`$ | Lemma T4 part 1 (corner 2); $`\delta'_b(R_Y)<1`$ |

*Tests.* Review 54: the continuation of $`\log z`$ along the turn against $`v\to-v`$, for M0, E0, N0, N3, N4 and the turns of F0 and F5, agrees to $`3\times10^{-13}`$; with a radius that lets $`z`$ vanish in the disc the two differ by $`2\pi i`$ in many cases, as they must.
Review 55: the same for N1, N2, F1, F3 (with Lemma M's sweep), F4 and the caps, 400 points per row, mismatch at most $`10^{-9}`$; its controls fire for N1 and F3's $`b`$-chart, and none fired for F1.

## Lemma K5 ($`K'`$ is absolutely integrable)

Assume (C1) to (C8), $`0<\eta<\tfrac12`$ and $`|\operatorname{Re}p|<1-\eta`$. Then $`\int_{K'}|z^p\Omega_\eta|<\infty`$.

*Proof.* By Lemma K1, $`K'`$ is, over the real base points and before step 3 is applied, the union of the chords over $`Z_2`$ and $`Z_3`$, the joins, and $`W`$. (Step 3 changes the chords only.)
1. *$`W`$ and the joins.* These are the real points of the rows N3, N4, F3, F4, M2, X0 and of the join rows. By Lemma K2 the density is at most $`C\,a^{\lambda-1}\mathcal M\,|\sin\vartheta|^{2\eta}`$, with $`\mathcal M`$ integrable over the fibre domain. $`a^{\lambda-1}`$ is integrable at 0, because
   $`\lambda\in\{\eta,2\eta\}`$ is positive. In rows without a radial coordinate there is nothing more.
2. *The chords.* On a chord $`x`$ runs on $`H`$ and $`d=y(1-x)`$ is real and positive. Next to (2,3), $`\rho=\beta(1-\beta)d`$, with an additional factor $`b`$ in the far rows, where $`y`$ is measured in units of $`b`$; around (3,4), $`c=d`$. In the coordinates (radial, $`y`$, $`x`$, angle) the density is
   at most $`C\,a^{\lambda-1}|y|^{\eta-1}|1-x|^\eta\,|x|^{-1-\operatorname{Re}p}|\sin\vartheta|^{2\eta}`$, or with $`|x|^{-1-\operatorname{Re}p}`$ bounded as well: by A″ in the middle and along (3,4), and by Lemma T4 part 1 at the corners. Their
   estimates use only $`|x|\le1`$ and $`|1-x|\le2`$, which hold on $`H`$; and $`|x|\ge0.4`$ there. At fixed $`x`$, $`|y|^{\eta-1}|1-x|^\eta|dy|=d^{\eta-1}dd`$. So the density is at most $`C\,a^{\lambda-1}d^{\eta-1}|\sin\vartheta|^{2\eta}`$ in the coordinates $`(a,d,x,\vartheta)`$, with $`|dx|`$ on $`H`$.
   $`d`$ is bounded, by $`|y|\le r_t`$. This is integrable for $`\eta>0`$.
3. The chords, the joins and $`W`$ are finitely many pieces, in each of the two edge pieces. On $`X'`$ the lift adds the factor $`\int_{-1}^1(1-t^2)^{\eta-1}dt=B(\tfrac12,\eta)`$, finite for $`\eta>0`$ (with Lemma P's constant it becomes $`\pi^{\eta+1/2}/\Gamma(\eta+\tfrac12)`$, between 1 and $`\pi`$; *The order of the limits*). $`\blacksquare`$

*What it gives.* $`\int_\Sigma=\int_K=\int_{K'}`$ and Proposition F's condition on $`\int|z|^{\pm\sigma}|\Omega|`$ for $`K'`$ as a whole, at $`p=\pm\sigma`$.

*What it rests on.* Lemmas K1 and K2, A″, T4. The bound is not uniform as $`\eta\to0`$, and need not be.

*Test* (criteria registered first). The density on the chords of all five kinds, from the propagators, over $`a^{\lambda-1}d^{\eta-1}|\sin\vartheta|^{2\eta}`$, for 12 decades of $`d`$ and 10 of $`a`$, at two squares, $`p=\pm0.15`$ and $`\eta=0.3`$, 0.05: it does not grow (at most 1.02 over the first
three decades), and with $`d^{\eta-1/2}`$ it grows by more than $`10^4`$. The first run failed around (3,4), by cancellation in $`\rho-\kappa^2`$; the diagnosis was written before the rerun. Review 55 repeated the test with its own code: it failed as registered in 3 of 40 cases, by scatter in $`\beta`$, and passed post hoc with the same points in every decade (growth at most 1.12).

## Proposition F, step 2, re-derived

For $`p`$ on Lemma 3's two lines,
$`\int_{K'}z^p\Omega=\sum_cP_p(Q_c)+\int_{R^\sharp}z^p\Omega`$, row by row of Table K, each row's identity analytic in
$`p`$ on its range.
- *Non-compact rows.* In step 3 of Proposition F the chains of $`\tilde A_c`$ are the compact squares and rectangles.
  The rows with a circle and the keyhole outside the tubes (N3, N4, F3, F4) are not compact. This corrects the earlier
  draft's "these are compact".
- *What Fubini over $`p`$ needs* for a weight superposed from powers on Lemma 3's lines: $`\sup|\operatorname{Im}L|`$ on
  every (a1) chain at complex radial values must stay inside the strip. The known bounds are Lemma T4's
  $`\bar\Delta`$, up to 1.54 at corner 2; Lemma Q′ item 4; and Lemma Q″'s $`\operatorname{Arg}_A`$ and
  $`\operatorname{Arg}_B`$. On the $`b`$- and $`\lambda`$-charts Lemma K2 item 5 now gives one, below $`2\pi`$ in all at the
  certified sets (checked by review 51). A″ part 1 already asks the weight to be holomorphic on
  $`|\operatorname{Im}L|<2\pi+\delta`$, so these bounds ask for nothing new.
- *Proposition F's condition $`\int_X|z|^{\pm\sigma}|\Omega|<\infty`$* (its step 3), chain by chain. For a real
  exponent, $`|z^{\pm\sigma}|=|z|^{\pm\sigma}`$ exactly, since $`|e^{\pm\sigma L}|=e^{\pm\sigma\operatorname{Re}L}`$, also on chains
  at complex radial values. Proposition F takes $`0<\sigma<\tfrac12\min(\eta,\tfrac12-\eta,1/m)`$, so $`p=\pm\sigma`$ is a real
  exponent in this proposition's range, with $`p\ne0`$. Hence:
  - on the (a1) rows the condition is step 4's domination at $`p=\pm\sigma`$;
  - on the (a0) rows it is their absolute integrability at $`p=\pm\sigma`$ (step 8);
  - on the tori $`\tilde T_c`$ it holds because they are compact and the integrand is continuous there;
  - on the chains of kind (b) it holds trivially, since the form restricts to zero.

  So the condition adds nothing beyond the dominations already needed for $`z^p`$, which are Lemma K2.
  - For $`K`$ and $`K'`$ as whole chains (the equalities $`\int_\Sigma=\int_K=\int_{K'}`$ of Proposition F, step 1) the
    condition is the absolute integrability of $`K'`$, which is Lemma K5.
- *For $`z^p`$ alone* nothing more is needed.
- *Not touched here:* the double pole is an input to Proposition F (GATE_6_BOUNDS Theorem M), and its scope needs
  $`h_0/w\le0.33`$.

## The conditions on the radii

They replace the first draft's "$`R_b\le0.3`$, $`R_Y\le0.05\min(1,T)`$", which came
from a guard in `far_end_corner` and is not proved. In the order chosen:
- (C1) Near end:
  - T′'s $`\delta(R)<1`$ and $`\tilde R/(1-R)\le R`$;
  - Lemma T4's near $`\bar q<1`$ at $`(R_\beta,R_y)=(R,\tilde R/(1-R))`$, the band's largest $`|y|`$;
  - $`\max_{0\le\beta\le R}\delta_\beta(\tilde R/(1-\beta))<1`$ (Lemma A‴'s near tube).
- (C2) Corner 1: Lemma T4's $`\bar q_1<1`$ at $`(R_b,R_Y)`$; $`\max_{b\le R_b}\delta_{1-b}(bR_Y)<1`$.
- (C3) Corner 2: Lemma T4's $`\bar v<1`$ and $`\bar q_2<1`$ at $`(R_b,R_Y)`$.
- (C4) The middle and the edge $`(3,4)`$: $`\max_{[R,1-R_b]}\delta_\beta(R_y)<1`$; $`\max_{b\ge R_b}\delta'_b(R_Y)<1`$;
  $`R+R_b<1`$; and the tube zones around $`(2,3)`$ and $`(3,4)`$ (the base points where each tube's chord exists, with
  their joins) are disjoint over $`[R,1-R_b]`$, without which M0/E0 and M1/E1 could overlap (missing from the first
  revision; review 48).
- (C5) Proposition R part 2, Lemma M and the tube profile:
  - Proposition R part 2's $`A_1\ge1`$, $`A_3>\max(1,A_1)`$ and $`r_0(1+A_1)\le R_Y/5`$;
  - Lemma M's four conditions, the fourth in the form $`k-\sqrt{c_1}>\sqrt{c_1/2+R_Y}`$ (its square also allows
    $`\sqrt{c_1}>3.4k`$, where the tiling and Lemma Q′ fail; review 50), $`Y_{\max}\le A_3-A_1`$ and $`A_3>(1+R_x)A_1`$;
  - $`R_y\ge R_xR_Y`$ and $`R_x=R_b`$. With $`R_x<R_b`$ the rows F5 and E0 would overlap.
  - $`R_x^2R_Y/5\le\nu_1/4`$: Proposition P′'s quarter claim next to the near corner, used through A‴ item 2 and
    by Lemma Q (missing from the first revision; review 48).
- (C6) The lemmas at complex base points:
  - Lemma Q's three conditions ($`R_x\le0.1`$, $`R_x^2A_1\le R_Y`$, $`c_1\ge2.4R_Y`$) and $`A_3-1\ge R_x/A_1`$ (its moved end);
  - Lemma Q′'s (Q′1), with strict inequality, (Q′2) and (Q′3), and its item 4's bound below $`\pi`$;
  - $`R_xA_1\le2c_1+\bar P`$, with $`\bar P`$ of Lemma Q′. Then $`R_x(A_3+R_xA_1)\le q<1`$, which Lemma K2 uses in the $`b`$-chart. It does
    not follow from the other conditions: they all hold at $`T=\tfrac1{10}`$ with $`R_x=\tfrac1{200}`$, $`A_1=100`$, $`A_3=199.8`$,
    where $`R_x(A_3+R_xA_1)=1.0015`$ (review 51);
  - Lemma Q″'s conditions with $`(R,\nu_1,r_{\max})`$, and $`r_0\le r_{\max}\le0.02`$ (the upper bound is used in its proof; review 57).
- (C7) Part 1's charts (Proposition R's proof, made explicit):
  - $`\nu_1\ge1.4\tilde R`$, so that the second region misses the tube around $`(2,3)`$ and A″'s chord, and the joins lie
    in Lemma Q″'s first region;
  - $`T\big[(1-r_{\max})-\delta_Q(1+r_{\max})\big]>1.4\,R_Y\max_{0\le b\le1}(T+1-b)b`$, so that part 1's regions miss
    the tube around $`(3,4)`$ and its chord. On that tube $`x_{04}^2=-(T+1-b)bY`$ exactly (T″), while Lemma Q″ bounds
    $`|x_{04}^2|`$ below by the left side on part 1's regions, lips and circle, at complex radial values too. This
    replaces "$`R\nu_1`$ below $`T/(T+1)`$ by more than the width of the tube".
- (C8) $`r_0\le\tilde R/5`$ (Proposition R′; it also gives $`3r_0\le\tilde R`$, which Lemma Q″ uses).

*At $`T=1.7`$* (runs 47b and 47d, post hoc; certified in Arb at 128 bits; `geocusp.chain_radii` repeats it): $`R=0.05`$, $`R_b=R_x=0.1`$, $`R_Y=0.02`$,
$`\tilde R=0.02`$, $`R_y=R_bR_Y=0.002`$, $`r_0=R_Y/11`$, $`c_1=0.05`$, $`Y_{\max}=0.5`$, $`A_1=1.2`$, $`A_3=2.2`$, $`\nu_1=0.5`$,
$`r_{\max}=0.02`$.
- Each one-dimensional maximum is enclosed on 4000 closed subintervals, with no sampling. Review 47 reproduced every
  margin at $`T=1.7`$ in mpmath interval arithmetic at 60 digits, with exact endpoints. Review 48 reproduced every
  margin at all three sets, and certified the two conditions added after it: $`R_x^2R_Y/5\le\nu_1/4`$ (margin
  0.125) and the disjoint tube zones (smallest separations 0.035 to 0.057 over the three sets).
- $`\tilde R/(1-R)\le R`$ holds exactly ($`0.0211\le0.05`$); runs 47b and 47d did not evaluate it.
- (C1): $`\delta(R)=0.292`$; $`\bar q=0.151`$; near tube 0.145.
- (C2): $`\bar q_1=0.571`$; corner-1 tube 0.599.
- (C3): $`\bar v=0.046`$, $`\bar q_2=0.786`$.
- (C4): middle 0.567; edge $`(3,4)`$ 0.609.
- (C7): $`0.5\ge0.028`$; $`0.758-0.048=0.710`$.
- The smallest margins:
  - exact: $`c_1-2.4R_Y=0.002`$;
  - in Arb: Lemma M's first condition, 0.01, and its third, 0.046.
  - Lemma Q′'s margins are 0.155 and 0.653; Lemma Q″'s are 0.868, 1.267, 0.446 and 0.894.
- Four non-strict conditions hold with equality, checked in exact rationals: $`r_0(1+A_1)=R_Y/5`$, $`R_y=R_xR_Y`$,
  $`R_x=0.1`$ and $`R_x=R_b`$.
- The run as registered (run 47) failed on an enclosure defect: a NaN where a ball overhung $`\beta=0`$. It is kept.
- *Controls.*
  - The first draft's guard, $`R_b=0.3`$ and $`R_Y=0.05`$, fails (C2), (C3), (C4) and Lemma M's first condition, as
    required: $`\bar q_1=1.07`$, $`\bar q_2=3.5`$. So that guard was not sufficient. This control lies far outside the
    conditions.
  - A sharp control (run 47d) at $`T=0.6`$: $`\bar q_2=1`$ at $`R_Y^*=0.01900`$. At $`0.98R_Y^*`$ every condition holds;
    at $`1.02R_Y^*`$ only $`\bar q_2<1`$ fails. This was checked over (C1) to (C6) only; review 48 repeated it.

*Other $`T`$* (post hoc, from a family registered in advance; run 47d with $`R_x=R_b`$):
- At $`T=0.6`$, $`R_Y=\tilde R=r_{\max}=0.01`$, $`R_x=R_b=0.0912`$: every condition holds. This set is a post hoc change
  to a member of the registered family, and its smallest margin is $`R_Y-R_x^2A_1=1.9\times10^{-5}`$.
- At $`T=4`$, $`A_1=1.45`$, $`A_3=2.45`$, $`r_0=R_Y/(5(1+A_1))`$: every condition holds.
- *The second edge piece* (run 47e, post hoc, after review 51). All conditions, including those added after reviews 48, 50
  and 51, are certified in Arb at 128 bits at $`T`$ and at $`T'=1/T`$:

  | Square | Radii at $`T`$ | Radii at $`T'=1/T`$ |
  | --- | --- | --- |
  | $`T=1.7`$ | the set above | the set of $`T=0.6`$ |
  | $`T=0.6`$ | its set | the same set |
  | $`T=4`$ | its set | $`R_Y=\tilde R=r_{\max}=0.00437`$, $`R_x=R_b=0.0615`$, $`R_y=R_xR_Y`$, $`R=0.0164`$, $`\nu_1=0.0831`$, $`c_1=0.0121`$, $`A_1=1.07`$, $`A_3=2.06`$, $`Y_{\max}=0.5`$, $`r_0=R_Y/(5(1+A_1))`$ |

  - The last set was found by review 51's search and changed once after a failure. Its smallest margin in Arb is 0.0034.
  - Controls: the set of $`T=1.7`$ fails at $`1/1.7`$, on $`\bar q_2=1.074`$ alone; the set of $`T=4`$ fails nine conditions at $`1/4`$;
    the last set with $`R_Y=0.02`$ fails eight.
- So the conditions are certified non-empty for both edge pieces at the squares $`T=0.6`$, 1.7 and 4.
- *Every $`T`$ from $`\tfrac14`$ to 4* (31 December 2026; criteria first). Two of the sets above are enough: the radii of $`T'=\tfrac14`$ for $`\tfrac14\le T\le1`$ and those of $`T=4`$ for $`1\le T\le4`$. All conditions are certified in Arb on 50 closed intervals of $`T`$
  that match at rational ends (`chain_radii.cover`). The range is its own reflection under $`T\to1/T`$, so it serves both edge pieces. Controls: each set fails near the far end of the other's range.
  The conditions are not shown for all $`T>0`$. That the other results hold over the range is the next section but one.

*Run 46's coverage* is less than "the full regions":
- its $`b`$-chart box excludes $`P<0.028`$ and does not impose $`c\ge c_1`$;
- its near charts use the circle radius $`\tilde R/4`$ rather than $`r_0`$.

*The remaining parts of the proof.* The chains of kind (b), their signs and their spans are Lemma K3. The lifts used in steps 4 to 6 are Lemma K4. The absolute integrability of $`K'`$ is Lemma K5.

## What the proposition depends on

These are part of the statement, not open steps. All have had internal review only.
- *The squares.* The proposition is for squares at which (C1) to (C8) can be met for both edge pieces. They are certified for every $`T`$ from $`\tfrac14`$ to 4 (`geocusp.chain_radii`, in Arb).
- *For step 1.* Theorem L, with what it uses: Proposition H (a) in $`D`$ dimensions, Lemma S, Theorem 13.3 of [CUSP_LOCAL_MODEL](CUSP_LOCAL_MODEL.md), and the contour certificate of [GATE_6_CONTOUR](GATE_6_CONTOUR.md) section 9, which holds
  at every such square (*Why the range of squares is allowed*). Proposition H's constant $`c_{\rm out}`$, for long a numerical estimate, now has a proved lower bound (Lemma H2′ in GATE_6_GLOBAL).
- *For the other steps.* Lemmas J, M, O, P, Q, Q′, Q″, T2, T4 and A‴; Propositions A″, P′, R, R′, T′ and T″. Lemma S′ is used where the identities on the slices are integrated.
- *For step 8 and the consequence on the double pole.* Proposition H (b), with Lemmas S and S′, for $`\int_\Sigma z^p\Omega=\int_Kz^p\Omega`$ (missing from this list before review 58); Lemma T3; Propositions T‴ and T⁗; GATE_6_BOUNDS Theorem M; the continuation in $`p`$ of run 41.
- *What is not used.* Proposition H at $`\varepsilon=0`$, with Lemmas H2″, H5, H5′, H5″ and H7. That step belongs to condition 2 (the amendment's item (a)). Nor is GATE_6_PROOF part 13's hypothesis (T), which is not well posed at the near ends. It belongs to the statement about classes (Theorem C), not to this identity of chains.

## Why the range of squares is allowed

Until review 57 the proposition was stated at $`T=0.6`$, 1.7 and 4. Nothing in its proof is special to them:
1. *Radii.* (C1) to (C8) are certified for every $`T`$ in $`[\tfrac14,4]`$, as above. Lemmas K1 to K5 use the square only through them.
2. *The contour certificate.* The conditions of GATE_6_CONTOUR section 9 and (Q4) hold in interval arithmetic for $`2.5\times10^{-15}\le s/t\le4\times10^{14}`$, with constants chosen square by square. Lemma H2′ bounds $`c_{\rm out}`$ below for $`0.023\le T\le43`$.
3. *Proposition H.* Its text quotes numbers for the default square, but its free parameters can be chosen at each square in this order: the constants of the certificate; $`w`$; then $`\delta_1`$ small against them
   ($`\delta_1^2<\delta_0`$, $`4|p_1|\delta_1\le\min|a_i(x_j)|`$ over the non-zero ones, the ball of radius $`\delta_1`$ in the inner zone); then $`h_0=v_{\max}`$ small. The only lower bound on $`\delta_1`$ is $`O(h_0^2)`$, so the choices do not conflict. Every condition used in its parts (a) and (b)
   with the regulator then holds, because its left side tends to 0 with $`h_0`$ and its right side does not (the constants of Lemmas H3 and H4 come from compactness and may depend on $`h_0`$):

   | Condition | Left side | Right side |
   | --- | --- | --- |
   | $`N_i`$ near the cone: $`2v_{\max}^2+4h_0v_{\max}\vert p_1\vert<\delta_0/2`$ | $`O(h_0^2)`$ | certificate |
   | $`h_0\theta/w\le\tfrac14`$; $`h_0/w\le0.33`$ (Theorem M, Lemma S′) | $`O(h_0)`$ | constant |
   | $`\delta_1>\max(4,96C_1/\min\vert D_j\vert)h_0^2\vert p_1\vert/w`$ | $`O(h_0^2)`$ | $`\delta_1`$ |
   | (M″) outside the strips: $`Eh_0^2\le B_*/9`$, steps 1 to 5 with $`B_*=9Eh_0^2`$ | distances $`O(h_0)`$, $`\rho`$ $`O(h_0^2)`$ | $`a_1`$, $`\rho_1`$, $`1-2b_0>0`$ |
   | closing edges, wrong side: $`C'E(h_0/w)^2B/\nu^2\le1`$, and the $`h`$-term of $`K_i`$ | $`O(h_0^4)`$, $`O(h_0)`$ | constants ($`C'`$ depends on $`\delta_1`$) |
   | cusp balls, wrong side: (M″) can fail only where $`\vert a_i\vert\le C(h_0)d^2`$, that is next to $`L_i`$ | $`C(h_0)=O(h_0^3)`$ | $`\vert a_i\vert\ge c\,d`$ next to the other lines |
   | blend and outer zones: $`(h_0/w)(v_{\max}+2h_0\vert p_1\vert)\le c_{\rm out}`$ | $`O(h_0^2)`$ | Lemma H2′ |
   | where $`b_i<0`$: $`(v_{\max}+h_0\vert p_1\vert)^2\le\tfrac12\vert x_{0i}^2\vert`$ | $`O(h_0^2)`$ | $`\delta_0`$, $`c\vert n_i\vert`$ |

   No later step compares $`h_0`$ with the radii of the keyholes, or needs one $`h_0`$ for all $`T`$. ($`\delta_1=0.02`$ meets both upper bounds at 41 sampled squares of the range.)
4. *The other cited results* restrict the radii, and not $`T`$. The numbers in their proofs follow from (C5) to (C7) or are tests. The special values $`\beta=-T<0<1`$ never meet or change order.

Internal review 57 examined this argument twice, asked for the changes made here, and found no $`T`$ in the range at which a step fails.

## The order of the limits

Item (b) of the amendment (GATE_6_PROOF section 6) asks for every limit in order, with each interchange justified. For $`z^p`$ with $`\operatorname{Re}p\ne0`$ the limit $`\eta\to0`$ at fixed $`p`$ leaves the range of
Proposition CH, so run 41 continues in $`p`$ first. On the line $`\operatorname{Re}p=0`$ this is not needed: $`0<\min(\eta,\tfrac12-\eta)`$ for every $`\eta`$ in $`(0,\tfrac12)`$.

*The form.* $`\Omega_\eta`$ is taken with Lemma P's measure $`\frac{\pi^\eta}{\Gamma(\eta)}\mu^{\eta-1}d\mu`$ on the lift. The fibre then contributes $`\frac{\pi^\eta}{\Gamma(\eta)}B(\tfrac12,\eta)=\pi^{\eta+1/2}/\Gamma(\eta+\tfrac12)`$
(called $`c_\eta`$ in Lemma P; on this page $`c_\lambda`$ is always $`(e^{2\pi i\lambda}-1)^{-1}`$), which lies between 1 and $`\pi`$ for $`0<\eta\le\tfrac12`$. With $`\mu^{\eta-1}d\mu`$ alone the factor $`B(\tfrac12,\eta)\sim1/\eta`$ would remain, and statement 2 below would be false.

**Proposition OL.** Keep the setting of Proposition CH, fix $`\eta_0<\tfrac12`$, and let $`p=i\tau`$ with $`\tau`$ real. The supports of $`\Sigma`$, $`K`$, $`K'`$, $`\tilde T_c`$ and of the pieces of $`R^\sharp`$ do not depend on
$`\eta`$ or $`\tau`$; only the coefficients $`c_\lambda`$ and the local system do. For $`0<\eta\le\eta_0`$:
1. for $`\tau\ne0`$, Proposition CH holds at $`(i\tau,\eta)`$ as it stands;
2. $`\Big|\int_\Sigma z^{i\tau}\Omega_\eta-\sum_cc_c\int_{\tilde T_c}z^{i\tau}\Omega_\eta\Big|\le\dfrac C\eta`$, where $`C`$ depends on $`\eta_0`$, $`T`$, the radii and a bound for $`|\tau|`$, and not on $`\eta`$;
3. statement 2 holds at $`\tau=0`$ ($`F=1`$) as well, as a statement about integrals.

So $`\lim_{\eta\to0+}\eta^2\int_\Sigma z^{i\tau}\Omega_\eta=\lim_{\eta\to0+}\eta^2\sum_cc_c\int_{\tilde T_c}z^{i\tau}\Omega_\eta`$ at fixed $`\tau`$, without a continuation in $`p`$. Both limits exist: $`\eta^2c_\eta^{\,2}\to-1/(4\pi^2)`$ and
$`\eta^2c_{2\eta}c_\eta\to-1/(8\pi^2)`$, and the integrals over the compact tori are continuous at $`\eta=0`$.

*What is new.* Not the equality of the two limits: Theorem 13.2 and section 11.2 of [CUSP_LOCAL_MODEL](CUSP_LOCAL_MODEL.md), with Lemma T4, give it as a statement about integrals. New is that it follows from the identity of chains with no continuation in $`p`$.
(That $`z^{i\tau}`$ stays in the range for every $`\eta`$ was already used for periods, in part 3 of the proof of Proposition F.)
$`F=1`$, which $`p\notin\mathbb Z`$ excludes from Proposition CH, is reached by continuity at $`\tau=0`$, as a statement about integrals; it fixes the normalisation (item (c)).

*The split depends on the radii.* The tori and $`R^\sharp`$ each have a term in $`1/\eta`$ that depends on where the corners are cut; only the sum does not. Example (first edge piece, $`T=1.7`$, $`F=1`$, in units where the edge piece is $`4\pi i/\eta^2`$):
with the near corner cut at 0.05 the tori have $`-90.0i/\eta`$ and the remainder $`+90.0i/\eta`$; at 0.02 these are $`\mp101.6i/\eta`$. The total has no term in $`1/\eta`$ there. So the single pole of $`R^\sharp`$ must not be read as an intrinsic contribution of the edges.

*Proof.*
1. Proposition CH asks for $`p\notin\mathbb Z`$ and $`|\operatorname{Re}p|<\min(\eta,\tfrac12-\eta)`$. No condition among (C1) to (C8), and none on $`V`$, $`w`$, $`\delta_1`$, $`h_0`$ or the keyholes, contains $`\eta`$.
2. Integrate the identity over the chains.
   - Kind (b) contributes nothing. The (a0) rows are bounded by Lemma K2 with $`\sigma=0`$, uniformly for $`|\operatorname{Re}\eta|\le\eta_0`$. Its integral estimate is uniform near $`\sigma=0`$ because the circles of the keyholes are kept.
   - Each (a1) row has exactly one factor $`c_\lambda`$, $`\lambda\in\{\eta,2\eta\}`$, times an integral bounded in the same way. For real $`\eta`$, $`|c_\lambda|=1/(2\sin\pi\lambda)\le C/\eta`$, since $`2\eta_0<1`$. Only the tori have two factors.
   - $`|z^{i\tau}|=e^{-\tau\operatorname{Im}L}`$ is bounded on bounded sets of $`\tau`$, since $`\operatorname{Im}L`$ is bounded on every row (Lemma K2, item 5).
   - The second edge piece brings the factor $`T^\eta`$, $`L\to-L`$ and $`T\to1/T`$ (Lemma O), which change nothing here.
3. At fixed $`\eta`$ each integral is continuous at $`\tau=0`$: the supports are fixed, and for $`|\tau|\le1`$ the integrands are dominated.
   - $`\int_\Sigma`$: by Theorem 13.3 and Lemma 8 of [GATE_6_CONTOUR](GATE_6_CONTOUR.md) for unit powers, since $`e^{i\tau L}`$ is bounded on the strip. Lemma 8′ and the part of Lemma H4 for $`z^p`$ have constants that blow up as
     $`\operatorname{Re}p\to0`$; they are not used on this line.
   - The tori are compact, and $`R^\sharp`$ is covered by Lemma K2. At $`p=0`$ the two lips of a keyhole cancel and the circle remains. The forms with the circle shrunk, or with $`\sin\pi p`$ and $`(1-e^{2\pi ip})^{-1}`$, are not used.
   - The identity of chains is not claimed at $`p=0`$: $`E_b`$ in step 1 of Proposition CH is unique, and so continuous in the base point, only for $`p\notin\mathbb Z`$. $`\blacksquare`$

*The limits, in order.* Rows 1 to 9 are limits at fixed $`\eta`$ and $`p=i\tau`$, and need not be uniform in $`\eta`$. Row 10 is not exchanged with any of them. It needs that the absolute integrals of the rows of $`R^\sharp`$, without their factor $`c_\lambda`$, are bounded uniformly in $`\eta`$ (Lemma K2).

| # | Limit | Justification |
| --- | --- | --- |
| 1 | At $`\varepsilon>0`$, from the real domain to $`\Sigma`$: the face $`m=\varepsilon'\to0`$ and the side $`\varrho_0\to\infty`$, in either order | Theorem 13.3 (the bound on the face does not depend on $`\varrho_0`$) |
| 2 | $`\varepsilon\to0`$ on $`\Sigma`$ | Dominated convergence, Theorem 13.3 with Lemma 8 |
| 3a | From $`\Sigma`$ to $`\Sigma_1`$ with the regulator: at fixed $`\varepsilon`$ and $`\varrho_0`$ the face $`\varepsilon'\to0`$ and the tubes $`\delta\to0`$ around $`L_{12}`$, $`L_3`$, $`L_4`$; then the side $`\varrho_0\to\infty`$; then $`\varepsilon\to0`$ on both ends | Lemma H3; Theorem 13.3 and Lemma H4 with its unit powers |
| 3b | The same without the regulator (item (a) asks for this; Propositions CH and OL do not use it): $`\varepsilon'\to0`$, then $`\delta'\to0`$, then the radii of the tubes and $`\varrho\to\infty`$ along sequences | Proposition H at $`\varepsilon=0`$. At fixed tubes and $`\varrho`$ the face $`\varepsilon'`$ is $`O(\varepsilon'^{2\eta})`$ and the one in $`\delta'`$ is $`O(\delta')`$. The sequences come from one majorant by the coarea formula. That majorant does not suffice everywhere: next to the cusps Lemma H7 is needed, and at the edge $`(1,2)`$ the rank-one argument. The sequences may depend on $`\eta`$ |
| 4 | From $`\Sigma_1`$ to $`K`$: the arcs $`R_0\to\infty`$ at fixed $`\delta`$, then the exhaustion $`\delta\to0`$ | Lemma S; on $`\Sigma_1`$ Lemma H4, on $`K`$ Lemma S′, which also turns the iterated integral into the integral over $`K`$ |
| 5 | From $`K`$ to $`K'`$: slice by slice, then over the base | Cauchy's theorem on each slice; $`K`$ and $`K'`$ are absolutely integrable (Lemmas S′ and K5) |
| 6 | Inside the tubes (step 3 of Proposition CH): the lower end $`y\to0`$ of the chord (there $`d=y(1-x)`$) and of the product, and the end $`x\to1`$ | The form is $`\vert y\vert^{\eta-1}\vert1-x\vert^\eta`$ times a bounded function (A″ part 2, Lemma K5). So the face $`\vert y\vert=r`$ is $`O(r^\eta)`$, and the form vanishes at $`x=1`$ |
| 7 | The inner radius $`r\to0`$ of the rows with one radial coordinate (Lemma T2) | The boundary term is $`O(r^\lambda)`$ |
| 8 | The two inner radii $`r_1,r_2\to0`$ of the corner rows, in either order | $`O(r_1^{\lambda_1})+O(r_2^\eta)`$, with constants of order $`1/\eta`$ (Lemma T4) |
| 9 | The improper ends of the rows, among them $`u_3\to\infty`$, $`n\to0`$, $`\alpha_3-\alpha_2\to\infty`$, $`b\to1`$ | Absolute convergence at fixed $`\eta`$ (Lemma K2) |
| 10 | $`\eta\to0+`$ at fixed $`\tau`$ | Statement 2: $`\eta^2\int_{R^\sharp}=O(\eta)`$. The tori are compact and their integrands continuous up to $`\eta=0`$ |
| 11 | $`\tau\to0`$, at fixed $`\eta`$ or after row 10 | At fixed $`\eta`$ statement 3. After row 10, statement 2 is uniform for $`|\tau|\le1`$ and $`\eta^2c_c\int_{\tilde T_c}`$ is jointly continuous up to $`\eta=0`$, so rows 10 and 11 commute |

*Checks.* These test the consequence for integrals. They use no row sum of $`R^\sharp`$ and not $`\Sigma`$ itself, and they are not part of the proof.
- *Run 1* (first edge piece, $`T=1.7`$, $`p=0.3i`$, $`i`$, $`-0.7i`$ and 0, $`\eta`$ from 0.16 to 0.01; criteria first): $`\eta`$ times the difference converges, with successive differences in the ratio 0.54 at the last halving. Its two controls grew by 1.72 and 2.73 per halving, outside the
  registered window of 1.8 to 2.2. So by its own rule the run did not pass.
- *Run 2* is a re-analysis of run 1's integrals, with predicted control sizes. Leaving out one far corner, leaving out the near end, or giving the far corners $`c_\eta c_\eta`$ shifts the double pole by $`\tfrac14`$, $`\tfrac12`$ and $`-\tfrac12`$ of itself.
  Found: 0.254, 0.503 and $`-0.492`$; the correct sum gives 0.006.
- *Internal review 59* repeated the test with its own code for both edge pieces at $`T=\tfrac14`$, 1.7 and 4 and four values of $`\tau`$, down to $`\eta=10^{-4}`$: no $`\log(1/\eta)`$, and every control fired. It also integrated $`|\Omega_\eta|`$ over 21 rows at three values of $`T`$: each converges as $`\eta\to0`$,
  and a control with a second factor grows tenfold per decade of $`\eta`$ (floating point, with two simplifications: Lemma M's sweep in F3, and the cut of the joins). (Its first run of the rows failed as registered, by a badly chosen clause; the pass uses an amended one.)
- `tests/test_order_of_limits.py` repeats the comparison with the library's own tori.

## The amendment's items (a), (c) and (d) for this chain

This assembles results stated elsewhere; nothing in it is new. Item (b) is *The order of the limits*. Scope: both diagonals spacelike, $`\tfrac14\le T\le4`$, $`z^p`$, with $`F=1`$ as a statement about integrals only, conditional on the internally reviewed results above.

**(a) One regulator and one prescription.** Both sides carry the same form $`z^p\Omega_\eta`$. The identity of chains contains no $`-i0`$: $`\Sigma`$ already sits at $`\varepsilon=0`$. What each step needs:

| Step | Kind | Rests on |
| --- | --- | --- |
| Real domain to $`\Sigma`$, at $`\varepsilon>0`$ | integrals only; at $`\varepsilon=0`$ the real domain meets the cones and is not a chain in the complement | Theorem 13.3 (13.4 for $`\operatorname{Re}p\ne0`$) |
| $`\varepsilon\to0`$ on $`\Sigma`$ | integrals | Lemma 8 (Lemma 8′ for $`\operatorname{Re}p\ne0`$) |
| $`\Sigma`$ to $`K+F_0`$ | chains, at $`\varepsilon=0`$ | Theorem L, with Proposition H (a) in $`D`$ dimensions and Lemma S; Lemma P for $`X'`$ |
| $`\int_\Sigma=\int_K`$ | integrals | Proposition H (b) with Lemmas H3, H4, S and S′; or Proposition H at $`\varepsilon=0`$ with S and S′ |
| $`K`$ to the tori and $`R^\sharp`$ | chains, at $`\varepsilon=0`$ | the rest of Proposition CH |

The amendment names Proposition H at $`\varepsilon=0`$ for (a). That controls the faces between $`\Sigma`$ and $`\Sigma_1`$; it does not reach back to the real domain. On the closure of each torus the four invariants do not vanish (Lemma T4 part 1) and the form is integrable at $`\mu=0`$, so the tori need no prescription.

**(c) The cycle, the sign and the normalisation.**
1. *The cycle.* At $`\eta=0`$ read $`\tilde T_c`$ as the reduced torus times the transverse circle, a 4-cycle in $`U`$. It is homologous to Lemma T3's $`T_C`$, and $`T_C`$ to example 36's own tube: first shrink $`|y|`$ (or $`|Y|`$) from $`R_2`$ inside the closed bidisc, where Lemma T4 part 1 keeps every invariant
   non-zero and $`|L-i\varphi|\le\bar\Delta<\pi`$, then apply the homotopies H1 and H2 (Lemma T3 parts 4 to 6, Lemma T4 part 3). On the way $`L`$ is single-valued and $`z^p`$ is entire in $`L`$. For $`\eta\ne0`$, $`c_c\tilde T_c-c_cT_C`$ is $`c_{\lambda_2}[\beta_0,R_1]\times S_{R_2}\times\ell`$ plus faces of kind (b) plus a boundary.
2. *The sign.* The signs $`+1`$ (near) and $`-1`$ (far) are both the orientation of $`\Sigma`$: the Jacobian of $`(\alpha,\rho,\beta)`$ is $`-\beta(1-\beta)y`$ in $`(\beta,y,x)`$ and $`+b^3(1-b)Y`$ in $`(b,Y,x)`$ at corner 1, with the same sign at corner 2, and $`x`$ runs clockwise. For the second piece use Lemma O.
   The period has the same sign at all six tori. Relative to example 36's form it is $`+1`$ (GATE_6_GLOBAL, "The sign relative to example 36"), in the incidence convention used there; in the mirror convention the factor $`-4i`$ between the forms and this $`+1`$ both change sign.
3. *The weight of each cusp.* $`\eta^2c_\eta^2\to-1/(4\pi^2)`$ at a near end, and the two far corners at one cusp add up to the same. The near ends are at $`x_2`$ and $`x_1`$, the far ends at $`x_3`$ and $`x_4`$ (Lemma O). So each cusp has weight 1.
4. *The normalisation.* For $`st\,d^Dx_0/\prod x_{0i}^2`$ each torus has the period $`-\tfrac\pi2(2\pi i)^3M[F]=4i\pi^4M[F]`$ at $`\eta=0`$; $`(2\pi i)^3M[F]`$ is that of the reduced form. The six terms add up to $`-\pi^2i\cdot4M[F]/\eta^2`$, the value the amendment asks for. At $`F=1`$ this is the double pole of the box.

**(d) Reviews.** Internal reviews 44, 47 to 51, 54 to 57 and 59 read this chain or parts of it; review 45 read Lemma Q″, on which it rests; review 58 read Lemma H2″ and led to one missing dependency being listed. What each accepted is in GATE_6_PROOF section 6. Review 61 read the first draft of this section; it computed the periods of 4 in Minkowski space at all six tori, for three squares and three weights, and its corrections are made. Review 62 read this version. No specialist has read any of it.

## Where the chains meet the boundary

Condition 2 asks for relative boundary data in a common resolved complement. This section gives them for the tori, for the rows of $`R^\sharp`$ of kinds (a1) and (a0) and, in outline, for $`K'`$. The chains of kind (b) are covered only in part, by Proposition W′ part 1. The space is Lemma C's $`\bar X'`$. $`E_{12}`$, $`E_{23}`$, $`E_{34}`$, $`E_{41}`$ are the divisors over the lines through two neighbouring cusps, and $`\sigma=\operatorname{Re}p`$.

**Lemma K6 (the ends).** Assume (C1) to (C8), $`0<\eta<\tfrac12`$ and $`|\sigma|<\min(\eta,\tfrac12-\eta)`$. For the first edge piece the closures in $`\bar X'`$ meet the boundary only as follows.

| Chains | Boundary met |
| --- | --- |
| the tori; rows N1, N2, M0, M1, F1, F3 ($`b`$-chart), F4, F5b, E0, E1 | $`Y'`$ |
| N3 | $`Y'`$; $`T_\infty`$ |
| N4 | $`Y'`$; $`T_\infty`$; the point $`P_0`$, on $`E_{12}`$ |
| F3 ($`\lambda`$- and $`\alpha`$-chart) | $`Y'`$; $`T_3`$ along $`L_3`$ |
| M2 | $`Y'`$; $`T_\infty`$, with $`T_3`$ at $`P_1`$ |
| X0 | $`Y'`$; $`T_3`$ along $`L_3`$; $`T_\infty`$, with $`T_3`$ at $`P_1`$; $`P_0`$ |

So no torus and no row of $`R^\sharp`$ of kind (a0) or (a1) meets a divisor over an edge at a finite point, $`E_{23}`$, $`E_{34}`$, a cusp divisor, $`T_4`$ or the vertex $`I`$. $`E_{12}`$ is met only at $`P_0`$, on the singular curve of Lemma C (Proposition W part 2). For the second piece exchange the labels $`1\leftrightarrow2`$, $`3\leftrightarrow4`$ (Lemma O): there $`T_4`$ takes the place of $`T_3`$.

*How fast.* The integral of $`|z^p\Omega_\eta|`$ over the part of a row within $`e`$ of an end is $`O(e^r)`$:

| End | $`r`$ |
| --- | --- |
| the edge of the transverse disc, on $`Y'`$ (every row and torus) | $`\eta`$ |
| $`\rho\to0`$ or $`c\to0`$, on $`Y'`$ | $`1+\eta`$ |
| $`T_3`$ along $`L_3`$ | $`1+\eta-\sigma`$ |
| $`T_\infty`$ at bounded $`\rho`$, $`B`$ away from 0 and 1 (N3, M2) | 3 |
| $`T_\infty`$ at bounded $`\rho`$, up to $`P_1`$ (X0 with $`b<R_b`$) | $`3-2\max(\sigma,0)`$ |
| $`T_\infty`$ up to $`P_0`$ (N4, and X0 with $`\beta<R`$), uniformly in the other coordinate | 1 (an upper bound; integrated over that coordinate the rate is 2) |
| $`T_\infty`$ with $`\rho\to\infty`$ (M2, X0) | $`2-\eta-\max(\sigma,0)`$, up to a logarithm |

Only the first rate tends to 0 with $`\eta`$, and there Lemma P's constant $`\pi^\eta/\Gamma(\eta)`$ keeps the integral bounded. Every other rate is at least 1. For the second piece replace $`\sigma`$ by $`-\sigma`$ (Lemma O).

*Proof.* The sections are $`T_i=x_{0i}^2-\mu`$, $`\mu`$ and $`T_\infty`$, on the embedding vector $`(1,x_0^2-\mu,x_0,m)`$.
1. *Bounded rows.* Where $`x_0`$ stays bounded, Lemma K2 bounds the four propagators below up to the powers of the row's coordinates in its table. The radial coordinate has a fixed modulus on a circle, or a positive lower bound in M0's and E0's base. For the tori the bounds are Lemma T4 part 1's, on the closed bidisc. What is left is $`x_{03}^2`$, with the factors $`q`$, $`b''`$ and $`b`$ in F3's two charts and in X0.
2. *At infinity.* With $`B=1-u_3/\alpha`$, the limits of $`T_1,T_2`$, $`T_3`$ and $`T_4`$ are proportional to $`B`$, $`1-B`$ and $`B+T`$. On N3 $`B\to\beta`$ with $`|\beta|=R`$. On N4 $`B\to0`$ only as $`n\to0`$. On M2 and X0 $`B`$ lies in $`[\beta,1]`$ up to $`O(1/|\alpha|)`$. So $`B+T`$ stays away from 0.
   $`|x_0^2-\mu|=O(|\alpha|)`$ on all of them, so $`I`$ is not met.
3. *Rates.* They are the tails of the integrals of Lemma K2's $`\mathcal M`$. In M2 and X0 the integral over $`u`$ comes first, at fixed $`\delta`$ (or $`w=\beta\delta`$), and gives $`\delta^{\eta+\max(\sigma,0)-3}`$ up to a logarithm. In X0 with $`b<R_b`$ and $`\rho`$ bounded, $`b\lesssim1/\delta`$ adds the factor $`\delta^{-(1+\eta-\sigma)}`$. For F4, $`c^{\eta-1}`$ on a fibre of length $`O(c)`$. $`\blacksquare`$

Proposition W has the same ends for the solid chains outside the tubes, for $`-1<p<0`$. What is added is the assignment to rows, the tube rows and the rates.

*The other chains.*
- The chains of kind (b) in $`R^\sharp`$ do reach further: $`E_{12}`$ along $`L_{12}`$, the divisor over $`x_3`$ and, for $`F_0`$, $`I`$ (Proposition W′ part 1). The inner end faces of M0 and E0 reach $`E_{23}`$ and $`E_{34}`$. The form vanishes on them, but their ends belong to the relative data. They are not tabulated here,
  and whether copies from neighbouring rows cancel there has not been shown.
- $`K'`$ has in addition the ends at which the radial coordinates tend to 0. There it meets $`E_{12}`$ (rows N), $`E_{23}`$ and $`E_{34}`$ (the tube rows) and the divisors over the cusps, with the exponents $`\eta`$ and $`2\eta`$ of Table K ($`\eta`$ at an edge is $`2\eta`$ in Lemma C's weighted coordinate).
- The sweeps $`c_\lambda D_R\times C`$ in $`W`$ reach the same divisors at the centres of their discs.
- $`\Sigma`$ and $`\Sigma_1`$ are locally finite in $`X`$ and the form is absolutely integrable on them (Lemmas 8 and H4). $`W_0`$ is locally finite. **The ends of $`\Sigma`$, $`\Sigma_1`$, $`W_0`$ and of the other parts of $`W`$** (the sweeps of $`E_b`$, $`Z_b`$ and $`Z_3`$, and step 6's chains) **are not tabulated divisor by divisor.** That is still missing.

*What it means for condition 2.* The contour reaches the divisors over the edges and the cusps. The tori do not. The rows of $`R^\sharp`$ of kinds (a1) and (a0) reach none of them at finite points; its chains of kind (b) do. This does not close the condition: $`R^\sharp`$ is not closed, its simple pole depends on the radii, and its contribution has not been computed as a number.

*Tests* (criteria first; both needed a second run).
- *Ends.* 15 million points, every improper coordinate over 12 to 18 decades, at $`T=\tfrac14`$, 0.6, 1.7 and 4: no forbidden contact. With the circles replaced by real segments, every row with a radial coordinate meets a forbidden divisor, as it must. The first run was not a pass: its range was too short to reach three of the claimed ends.
- *Rates.* Slopes of the exact density at three pairs $`(\eta,\sigma)`$, at $`T=1.7`$ only, with the other coordinates at one fixed value and F4's loop without its lips. The first run failed at F4 (a grid too coarse for the shrinking loop) and at one end at infinity (no allowance for the logarithm). The second passes, and the shortfall at infinity shrinks as predicted beforehand. The test did not look at X0's end at bounded $`\rho`$; the rate first stated there, 3, was wrong for $`\sigma>0`$. Review 62 found it and computed 2.600 at $`\sigma=0.2`$.
- `tests/test_chain_ends.py` repeats the first with fewer points. It samples; the lemma rests on its proof. Review 62 confirmed the table of contacts with its own code.

## What it does not say

- It is not a statement about closed or twisted cycles: $`\tilde T_c`$ is not a twisted cycle for $`\eta\ne0`$, and $`R^\sharp`$ is not closed.
- The double pole itself is an input (GATE_6_BOUNDS Theorem M; its scope needs $`h_0/w\le0.33`$).
- It does not close condition 2 of Gate 6. Proposition OL writes out item (b) of the amendment for this chain on $`\operatorname{Re}p=0`$ only; for $`\operatorname{Re}p\ne0`$ the continuation in $`p`$ of run 41 comes first.
  Items (a), (c) and (d) are gone through above. The relative data are given for the tori and the rows of kinds (a1) and (a0) (Lemma K6), not yet for the chains of kind (b), $`\Sigma`$ and $`W`$. Whether an explicit remainder answers the condition's last clause is undecided. Condition 1 is separate.
- It says nothing about a timelike diagonal, about other weights than $`z^p`$, or about squares outside $`\tfrac14\le T\le4`$. The bound on $`K'`$ in Lemma K5 is not uniform as $`\eta\to0`$.

## Evidence, not proof

- Run 48b summed the rows at $`T=1.7`$ for the piece $`0<\beta<1`$. For the second edge piece the radii are certified and the tiling and the bounds are tested; the sum of its rows at $`T=1.7`$ was checked in two runs.
  Run 48c finished *undecided* by its registered rule (deviations up to $`4.5\times10^{-5}`$, with error estimates of the same order): the auxiliary circle of one row (F3's $`b`$-chart) had been left at its place for $`T=1.7`$ and is not valid at $`T'=1/T`$.
  Run 48d, registered after that, moved this circle and recomputed that row only. It passed: both sums agree with the edge piece to $`8\times10^{-11}`$ relative at two parameter pairs, with error estimates below $`10^{-9}`$, and both controls fired.
  Run 48c's first launch had crashed after 45 tasks and one of its prechecks failed. All of this is kept.
- No integral can test the chains of kind (b), or the sign of an arc row and its join row changed together.
- Run 47's hash log was written after run 47d's output, so it cannot show that those criteria came first.
- Review 55 tested, with its own code and at two sets of radii, the boundary of each row against Lemma K3's table (differences at most $`2.5\times10^{-6}`$), the closure of the sum at three complex radial values (residue at most
  $`1.1\times10^{-7}`$), the signs of the rows, and the lifts of the rows that had not been tested. Limits: two of its controls did not fire or fell short (the tube faces of N3 and F3's $`b`$-chart; leaving out N1), no control fired for
  F1's lift, and one test failed as registered and passed post hoc. The end faces, the sign over $`\beta=0`$ and $`V`$ rest on the derivation by hand.
