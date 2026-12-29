# Normalisation: from the contour functional to the cusp anomalous dimension

This page derives the constant in

```math
g\,\partial_g\Gamma_{\rm cusp}=-8\,\mathcal I[F],\qquad
\Gamma_{\rm cusp}^{(L)}=-\frac4L\,M\big[\bar F^{(L-1)}\big],\qquad
M[f]=\frac1{2\pi}\int_{-\pi}^{\pi}f(e^{i\phi})\,d\phi ,
```

from stated definitions.
- *One loop.* The derivation is complete and takes no input from the value $`\Gamma^{(1)}_{\rm cusp}=4`$.
- *From two loops on.* The factor $`1/L`$ comes from the scaling $`\epsilon\to L\epsilon`$ of the exponentiated form,
  which is imported. That import is equivalent to the result itself (section 3).

The page also lists the conventions of the two papers the repository follows, and the printed equations in each
that disagree with the paper's own other equations (section 4):
- in [AHT], a factor 4 in (2.10), an overall sign in the strong-coupling (2.9), and a factor $`\pi`$ in (1.14);
- in [DOPTXZ], an overall sign in (2.30).

Sources:
- [AHT] N. Arkani-Hamed, J. Henn, J. Trnka, arXiv:2112.06956. Version 1 was read, and its equations are cited
  with that version's section numbering. Later versions and the journal version were not checked; they may
  correct the points of section 4. An HTML rendering numbers the equations consecutively: (1.2) is (2), (2.2) is
  (17), (2.10) is (25), (2.20) is (35).
- [DOPTXZ] L. Dixon, U. Oktem, S. Paranjape, J. Trnka, Y. Xu, S.-Q. Zhang, arXiv:2605.28926. Sections 2, 4, 5 and 6
  were read. Its equation numbers are counted from its TeX source, section by section; the count reproduces the
  labelled equations (2.17) and (2.34).

Nothing else from the literature is used, except the one-loop box and the three-loop coefficient $`88\zeta_4`$.

## 1. Conventions

| Item | Used here | [AHT] | [DOPTXZ] |
| --- | --- | --- | --- |
| Signature | mostly minus: spacelike separations have $`x^2<0`$; here $`s=x_{13}^2=-1`$, $`t=x_{24}^2=-T`$ | | |
| Coupling | $`g^2=g_{\rm YM}^2N/(16\pi^2)=\lambda/(16\pi^2)`$, planar limit | text before (1.2) | text after (2.14) |
| Cusp expansion | $`\Gamma_{\rm cusp}=\sum_{L\ge1}g^{2L}\Gamma^{(L)}`$; $`4,\,-8\zeta_2,\,88\zeta_4`$ | (2.3); (1.2) gives $`4g^2-8\zeta_2g^4+\dots`$ and $`2g+\dots`$ at strong coupling | text after (2.17): $`f_0^{(L)}=\Gamma^{(L)}/4`$ |
| Wilson loop | fundamental representation, divided by $`N`$, null square $`x_{i,i+1}^2=0`$ | (2.1) | |
| Double pole | $`\log W=-\sum_Lg^{2L}\Gamma^{(L)}/(L\epsilon)^2+O(1/\epsilon)`$, $`D=4-2\epsilon`$; the same for $`\log M`$ | (2.2), (2.23) | (2.17): $`(\log A_4)^{(L)}=-\Gamma^{(L)}/(L^2\epsilon^2)+\dots`$ |
| One loop | $`M^{(1)}=-\int\frac{d^Dx_0}{i\pi^{D/2}}\frac{x_{13}^2x_{24}^2}{\prod_ix_{i0}^2}`$ | (2.26), (2.27) | (2.15): $`A_4^{(1)}=e^{-\gamma\epsilon}[-4/\epsilon^2+\dots]`$ |
| Lagrangian insertion | $`g^2\partial_{g^2}\langle\mathcal O\rangle=-i\int d^Dx_0\,\langle\mathcal O\,\mathcal L(x_0)\rangle`$ | before (2.25) | |
| The function $`F`$ | $`\langle W\mathcal L(x_0)\rangle/\langle W\rangle=\pi^{-2}\,x_{13}^2x_{24}^2\,F(g;z)/\prod_ix_{i0}^2`$ | (2.4) | (2.33), $`F_n=\pi^2\langle W\mathcal L\rangle/\langle W\rangle`$, without the conformal prefactor; (2.34): $`F=-g^2\mathcal F`$ |
| Its expansion | $`F=g^2\sum_{L\ge0}g^{2L}\bar F^{(L)}`$, $`\bar F^{(0)}=-1`$, $`\bar F^{(1)}=\log^2z+\pi^2`$ | (2.5) to (2.8), (2.29) | $`\mathcal F=\sum_{L\ge0}g^{2L}\mathcal F^{(L)}=-F/g^2`$: $`\mathcal F^{(0)}=+1`$ (section 4, "the $`L=0`$ diagram … evaluates to 1"), $`\mathcal F^{(1)}=-(\log^2z+\pi^2)`$ (4.17). (2.30) prints $`-1`$ and $`\log^2z+\pi^2`$ (section 4 below) |
| Cross ratio | $`z=x_{20}^2x_{40}^2x_{13}^2/(x_{10}^2x_{30}^2x_{24}^2)`$ | (1.8) | |
| Functional | $`\mathcal I[F]=\frac1{2\pi i}\int_{\mathcal C}F\,\frac{dz}z=M[F]`$, cut on $`z<0`$ only | (2.19), (2.20) | (6.2), (6.3): $`\mathcal I(\mathcal F)=-\frac{g^2}{2\pi}\int\mathcal F\,d\phi=M[F]`$ |
| The relation | $`g\partial_g\Gamma=-8\,\mathcal I[F]`$ | (2.10) prints $`-2\,\mathcal I[F]`$ | (6.4): $`-8\,\mathcal I(\mathcal F)`$; (6.6): $`\Gamma^{(L)}=\frac2{\pi L}\int\mathcal F^{(L-1)}d\phi=\frac4LM[\mathcal F^{(L-1)}]`$ |

The repository's own measure. The regulated integral uses $`D=4+2\eta`$ ($`\epsilon=-\eta`$) and the measure
$`d^Dx_0/(-i\pi^{D/2})`$ with propagators $`x_{0i}^2-i0`$ (GATE_6_BOUNDS, step B). This is the complex
conjugate of the measure $`d^Dx_0/(i\pi^{D/2})`$ with $`x_{0i}^2+i0`$ used above. Both give the same real
number when both diagonals are spacelike, the only case the derivation below needs.

Sections 11 and 12 of CUSP_LOCAL_MODEL use the measure $`d\alpha\,d\beta\,d^{2+2\eta}y_\perp`$. In the units
$`s=-1`$ used there, $`d^Dx_0=|p_1\cdot p_2|\,d\alpha\,d\beta\,d^{2+2\eta}y_\perp=\tfrac12\,d\alpha\,d\beta\,d^{2+2\eta}y_\perp`$,
so that measure is twice $`d^Dx_0`$. Hence the form $`-2\pi^2i\cdot4M[F]/\eta^2`$ there, against
$`-i\pi^2\cdot4M[F]/\eta^2`$ in the plain measure (check N5 below).

## 2. One loop, from the definitions

*Route 1 (the amplitude).* By (2.26) and (2.27) of [AHT], $`\log M=g^2M^{(1)}+O(g^4)`$, with $`M^{(1)}`$ minus
the massless box in the measure $`d^Dx_0/(i\pi^{D/2})`$. When both diagonals are spacelike the box is

```math
I_{\rm box}=\int\frac{d^Dx_0}{i\pi^{D/2}}\frac{x_{13}^2x_{24}^2}{\prod_ix_{i0}^2}
=\frac{4}{\epsilon^2}+O\Big(\frac1\epsilon\Big)
```

(the standard result $`c_\Gamma\{2[(-s)^{-\epsilon}+(-t)^{-\epsilon}]/\epsilon^2-\log^2(s/t)-\pi^2\}`$, with $`s=x_{13}^2`$,
$`t=x_{24}^2`$).
- *The sign.* In mostly-minus signature with $`+i0`$, the Wick rotation makes this a positive Euclidean integral
  for $`s,t<0`$, so the double pole is $`+4`$. In mostly-plus signature the same expression changes sign.
- *Checks.* In the repository this is $`N_\eta(0)\to4`$ (GATE_6_BOUNDS, Theorem M). The parametric integral
  computed by pySecDec, which shares nothing with that route, gives 4.0000000000.

Comparing with (2.23): $`-g^2\Gamma^{(1)}/\epsilon^2=-4g^2/\epsilon^2`$, so $`\Gamma^{(1)}=4`$.

*Route 2 (the insertion).* Apply the Lagrangian insertion to $`\log W`$ and use (2.4):

```math
g^2\partial_{g^2}\log W=-i\int d^Dx_0\,\frac{\langle W\mathcal L(x_0)\rangle}{\langle W\rangle}
=\int\frac{d^Dx_0}{i\pi^2}\,\frac{x_{13}^2x_{24}^2}{\prod_ix_{i0}^2}\,F(g;z).
```

Here $`-i\cdot\pi^{-2}=1/(i\pi^2)`$, as in (2.24). By (2.2) the left side is
$`-\sum_Lg^{2L}\Gamma^{(L)}/(L\epsilon^2)+O(1/\epsilon)`$. At order $`g^2`$ the right side is
$`\bar F^{(0)}I_{\rm box}=-I_{\rm box}`$. So $`-\Gamma^{(1)}=-4`$ again.
- Replacing $`\pi^{D/2}`$ by $`\pi^2`$ changes only the single pole.
- $`\bar F^{(0)}=-1`$ holds in $`D`$ dimensions: by (2.25) at $`L=1`$ it is the one-loop integrand of $`\log M`$
  times $`\prod x_{i0}^2/(x_{13}^2x_{24}^2)`$.

*What the two routes share.* Neither uses the value of $`\Gamma^{(1)}`$. They are not independent, though:
- both rest on the box and on the relation (2.25) to (2.27) between $`\bar F^{(0)}`$ and $`M^{(1)}`$;
- route 2 sets the Wilson loop's pole, which is ultraviolet, equal to the infrared pole of the $`x_0`$ integral.
  This uses the duality of section 5 with one regulator for both.

## 3. All loops

At order $`g^{2L}`$ the right side of route 2 is the $`x_0`$ integral of the $`(L-1)`$-loop function in $`D`$
dimensions. Its double pole is $`4M[\bar F^{(L-1)}]/(L^2\epsilon^2)`$, not $`/\epsilon^2`$. Near each cusp the
$`L-1`$ inner integrations multiply $`\bar F^{(L-1)}(z)`$ by a power $`(\text{scale})^{-(L-1)\epsilon}`$, so each of
the two collinear integrals at a cusp carries the exponent $`L\epsilon`$. This is the $`(L\epsilon)^2`$ of (2.2),
the rescaling $`\epsilon\to L\epsilon`$ of the BDS form. It is imported, not proved here. Given the one-loop
constant, it is equivalent to the formula for $`\Gamma^{(L)}`$ below.

The repository's theorem on the double pole (CUSP_LOCAL_MODEL section 12, GATE_6_BOUNDS Theorem M) is for a fixed
weight with the regulator on $`x_0`$ alone. That is the case $`L=1`$ exactly. With the scaling,
$`-\Gamma^{(L)}/(L\epsilon^2)=4M[\bar F^{(L-1)}]/(L^2\epsilon^2)`$. So

```math
\Gamma^{(L)}=-\frac4L\,M\big[\bar F^{(L-1)}\big],\qquad
g\partial_g\Gamma=\sum_L2L\,g^{2L}\Gamma^{(L)}=-8\sum_Lg^{2L}M\big[\bar F^{(L-1)}\big]=-8\,\mathcal I[F].
```

What the higher loops test. Two and three loops reproduce $`-4\pi^2/3`$ and $`44\pi^4/45`$. The rules
$`-4LM`$ and $`-4M`$, with other dependence on $`L`$, fail at two loops. So these checks test the dependence on
$`L`$. The overall constant is fixed at one loop by section 2.

## 4. Printed equations that disagree with their own papers

*[AHT], version 1.*
- *(2.10), $`g\partial_g\Gamma=-2\,\mathcal I[F]`$.* With the paper's own (1.2), (2.5), (2.6) and (2.20) it gives
  $`2\Gamma^{(1)}=-2\bar F^{(0)}=2`$, that is $`\Gamma^{(1)}=1`$. Yet the paper says, just before its section 2.2,
  that (2.10) with (2.20) reproduces (1.2). Its own resummed tree graphs, (1.11) and (1.12), satisfy
  $`g\partial_g\Gamma_{\rm tree}=-8\,\mathcal I[F_{\rm tree}]`$ at every coupling tested: 30 digits at
  $`g=0.05`$, 0.15, 0.4 and 1 (check N7). Sections 2 and 3 above also give $`-8`$, and [DOPTXZ] (6.4) prints $`-8`$.
  So the $`-2`$ in (2.10) is a misprint for $`-8`$.
- *(2.9), the strong-coupling $`F`$.* Its circle mean is $`+g/4`$. With $`-8`$ that gives $`\Gamma\to-2g`$, against
  $`+2g`$ in (1.2); with the printed $`-2`$ it gives $`-g/2`$. No constant fits both weak and strong coupling, so
  (2.9)'s overall sign is opposite to the normalisation of (2.4) and (1.11). The equation is quoted from the
  paper's ref. [12], whose convention was not checked.
- *(1.13) and (1.14), the ladders.* (1.13) is normalised like [DOPTXZ]'s $`\mathcal F`$: it tends to $`+1`$ as
  $`g\to0`$. With $`F=-g^2\times(1.13)`$, the relation $`-8\,\mathcal I`$ gives $`\Gamma_{\rm ladder}=(4/\pi^2)\log\cosh(\sqrt2\pi g)`$,
  whose expansion starts at $`4g^2`$. The printed prefactor in (1.14) is $`4/\pi`$, a factor $`\pi`$ too large at
  every $`g`$ (check N7).
- No erratum was searched for.

*[DOPTXZ].* The paper's convention is $`\mathcal F=-F/g^2`$, so $`\mathcal F^{(0)}=+1`$. Five places show it:
- in section 4 the $`L=0`$ diagram "evaluates to 1", and the one-loop function is
  $`\mathcal F=-(\log^2z+\pi^2)`$ (4.17);
- the resummed ladder (5.4) has $`\mathcal F_{\rm ladder}(g,-1)=1`$;
- the tree graphs give $`F_{\rm tree}=-z/(1+z)^2`$ at strong coupling (5.9), in the $`F`$ normalisation of (2.34);
- the remark in its section 4 on "an overall minus sign defined in" (2.28), the definition of $`\mathcal F^{(L-1)}`$.

In this convention (2.34), (6.3), (6.4) and (6.6) agree with the relation derived here: (6.6) gives
$`\Gamma^{(1)}=\tfrac41\cdot1=4`$. The exception is (2.30), which prints $`\mathcal F^{(0)}=-1`$ and
$`\mathcal F^{(1)}=\log^2z+\pi^2`$, the values of [AHT]'s $`F^{(0)}`$ and $`F^{(1)}`$. Read with (2.30), (6.6) would
give $`-4`$ and $`+4\pi^2/3`$ (check N6). The misprint is (2.30).

*The repository.* The code computes $`\Gamma^{(L)}=-\tfrac4LM[\bar F^{(L-1)}]`$ with [AHT]'s $`F`$, the value derived
here. Some of its texts, however, copied [DOPTXZ]'s functional with (2.30), and so stated a convention whose
literal reading gives $`+4M_L/L`$. They are corrected together with this page:
- GATE_6_PROOF section 1;
- the docstring of `benchmark.cusp_coefficient_from_mean`, which also called the constant "a convention" that
  one loop "calibrates";
- GATE_6_CLOSURE's "Normalisation" paragraph.

GATE_6_FUNCTIONAL section 4 defers to GATE_6_PROOF section 1. One loop is now a check of the inputs (the box and
$`\bar F^{(0)}`$), not a calibration.

## 5. What is imported

- the Lagrangian-insertion identity, and the normalisation (2.4) of $`F`$;
- the finiteness of $`F`$ in four dimensions;
- the exponentiation (2.2)/(2.23), with the scaling $`\epsilon\to L\epsilon`$ used at $`L\ge2`$;
- the duality $`\log W\sim\log M`$ at the level of integrands (2.22), and the equality of the two double poles,
  (2.2) and (2.23), with the same $`\Gamma_{\rm cusp}`$. The Wilson loop's divergence is ultraviolet, the
  amplitude's infrared; the double pole is even in $`\epsilon`$.
- the three-loop coefficient $`88\zeta_4=44\pi^4/45`$, standard but not printed in (1.2);
- the relation of BDS's $`\gamma_K`$ (expanded in $`a=\lambda/8\pi^2=2g^2`$) to $`\Gamma_{\rm cusp}`$, through
  [DOPTXZ]'s $`f_0^{(L)}=\Gamma^{(L)}/4`$ (text after its (2.17)). This also needs the normalisation of the one-loop
  amplitude, which differs between the two expansions. Not re-derived here; the BDS paper was not re-read.

## 6. Checks

Criteria were fixed before the run. `tests/test_normalisation.py` reproduces N1b to N7.
- N1: the box's double pole is 4.
  - Registered run: FAIL. The check script used the Richardson formula for a quadratic error on a sequence
    with a linear one ($`N_\eta(0)\approx4+4\gamma_E\eta`$), which leaves $`4.000385`$. Kept as a failure.
  - N1b, post hoc and labelled: Neville extrapolation through the six values $`\eta=0.004/2^k`$, $`k=0,\dots,5`$,
    at 30 digits, gives 4 to $`4.8\times10^{-18}`$. pySecDec gives 4.0000000000.
- N2: section 2 gives $`\Gamma^{(1)}=4`$.
- N3: $`-\tfrac4LM`$ gives the three known coefficients to $`10^{-12}`$; the other two rules fail at $`L=2`$.
- N4: [AHT] (2.10) as printed gives $`\Gamma^{(1)}=1`$. [DOPTXZ] (6.4) with the $`F`$ of its (2.34) gives the known
  values.
- N5: the measure of CUSP_LOCAL_MODEL section 11 is twice $`d^Dx_0`$ (ratio $`2`$ to $`3\times10^{-15}`$). An
  internal review recomputed it with its own code, 2.0000000005 at $`\eta=0.35`$.
- N6 (post hoc, labelled; found while numbering [DOPTXZ]'s equations): its (6.6) read with its (2.30) gives $`-4`$
  and $`+4\pi^2/3`$. Read with its (4.17), it gives $`4`$ and $`-4\pi^2/3`$, as the rule used here does.
- N7 (post hoc, labelled; from the internal review):
  - [AHT]'s (1.11) and (1.12) satisfy $`g\partial_g\Gamma_{\rm tree}=-8\,\mathcal I[F_{\rm tree}]`$ to 30 digits at
    four couplings;
  - the circle mean of (2.9) is $`g/4`$;
  - $`(4/\pi^2)\log\cosh(\sqrt2\pi g)`$ satisfies the relation with $`F=-g^2\times(1.13)`$, and the printed $`4/\pi`$
    is off by exactly $`\pi`$.

An internal review (not a specialist review) checked the derivation, every quoted equation against
the two sources, and the measure remark. Its corrections are included: the misprint in [DOPTXZ] is (2.30), not
(2.34)/(6.6); [AHT] has the further disagreements of (2.9) and (1.14); the version read is stated.
