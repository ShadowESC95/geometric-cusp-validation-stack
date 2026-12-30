# The spectrum of the regulator at the cusp (a side note)

This note collects in one place what the examples `critical_regulator_kernel`, `regulator_spectrum`,
`regulator_spectral_edge`, `regulator_upper_edge`, `regulator_moment_crossover`, `complex_regulator`,
`regulator_interior_cusp` and `large_regulator_ratio` establish. It is about the size and shape of the error made
by a finite Feynman $`i\varepsilon`$. It is not part of the Gate 6 argument, and nothing there uses it.

## The kernel

Take the finite-frame loop integral of the examples (the one-loop box with an inserted point at finite distance and
its cancelling numerator, `cusp_regulator_scaling`), at distance $`\rho`$ from the cusp and with regulator $`\varepsilon`$.
Let $`\rho\to0`$ with

```math
\eta=\varepsilon/\rho^2
```

fixed. The limit $`F(z,\eta)`$ depends on the cross-ratio $`z>0`$ and on $`\eta`$ only. Here $`\eta`$ is the scaled Feynman
regulator. It is not the $`\eta`$ of dimensional regularisation used in the GATE_6 documents.

With $`t\in(0,\tfrac12)`$, $`q\in(t,1-t)`$ (`critical_regulator_kernel.check_reduction`, exact),

```math
F(z,\eta)=\int\frac{8t\,dt\,dq}{q(1-q)}\;\frac1{h-i\eta},\qquad h=\frac{4t\,\big(1-(1+z)t+(z-1)q\big)}{1+z}.
```

## Statements

Statements 1 and 3 are proved here. In statement 2, $`M_0`$ and $`M_1`$ are exact
(`large_regulator_ratio.critical_coefficients`), and $`M_{-1}`$ is derived in [examples/README](../examples/README.md), "Full
finite-frame integral at non-unit cross-ratios". Statements 4 to 6 are derivations of the leading terms, exact in their algebra and compared with
numerical values. Their remainders are stated as found, not proved.

Put $`H_+=\dfrac{\max(1,z)}{2(1+z)}`$, $`H_-=\dfrac{\min(1,z)}{2(1+z)}`$.

**1. Positive spectrum.** There is a density $`\sigma_z\ge0`$ on $`[0,H_+]`$, with $`\sigma_z=\sigma_{1/z}`$, such that

```math
F(z,\eta)=\int_0^{H_+}\frac{\sigma_z(h)\,dh}{h-i\eta}.
```

*Proof.* The weight is positive. At fixed $`t`$, $`h`$ is affine in $`q`$, with end values $`4t(1-2t)/(1+z)`$ and $`z`$ times that,
both positive for $`0<t<\tfrac12`$ and largest at $`t=\tfrac14`$. So $`0<h\le H_+`$, and $`\sigma_z`$ is the push-forward of
the weight. The exchange $`q\to1-q`$, $`z\to1/z`$ leaves $`h`$ and the weight unchanged. $`\square`$

So $`F`$ is a Stieltjes function of the Euclidean regulator $`\zeta=-i\eta`$, analytic off the segment $`\zeta\in[-H_+,0]`$.

**2. Moments.** With $`M_n=\int h^n\sigma_z\,dh`$,

```math
M_{-1}=F(z,0)=\pi^2+\log^2z,\qquad M_0=8\log2-4,\qquad M_1=4-\tfrac{16}3\log2,
```

the last two independent of $`z`$. These give the limit $`\eta\to0`$ and the expansion
$`F=iM_0/\eta+M_1/\eta^2+O(\eta^{-3})`$ for large $`\eta`$.

**3. Two-sided bounds.** For $`\zeta>0`$, that is $`\eta=i\zeta`$,

```math
\frac{M_0^2}{M_1+\zeta M_0}\;\le\;F\;\le\;\frac{M_0M_{-1}}{M_0+\zeta M_{-1}} ,
```

and for real $`\eta>0`$

```math
\frac{M_0}{1+(H_+/\eta)^2}\le\eta\operatorname{Im}F\le M_0,\qquad \frac{M_1}{1+(H_+/\eta)^2}\le\eta^2\operatorname{Re}F\le M_1,\qquad 0<\operatorname{Re}F<F(z,0).
```

*Proof.* $`1/(h+\zeta)`$ is convex in $`h`$. Jensen's inequality for the measure $`\sigma\,dh/M_0`$, whose mean is
$`M_1/M_0`$, gives the lower bound. $`h/(h+\zeta)`$ is concave. Jensen for $`\sigma\,dh/(hM_{-1})`$, whose mean is
$`M_0/M_{-1}`$, gives the upper one. For real $`\eta`$, write $`\eta\operatorname{Im}F=\int\sigma\,\eta^2/(h^2+\eta^2)`$ and
$`\eta^2\operatorname{Re}F=\int h\sigma\,\eta^2/(h^2+\eta^2)`$. $`\square`$

All the inequalities are strict for $`\zeta>0`$, since $`\sigma_z`$ is not a point mass. The bounds use only elementary numbers. The
upper one is exact at $`\zeta=0`$. As $`\zeta\to\infty`$ both have the correct leading term $`M_0/\zeta`$, and the lower one also the
next term, $`-M_1/\zeta^2`$.

**4. Small $`h`$, and the rate at which the regulator is removed.**

```math
\sigma_z(h)=h\big(A\log\tfrac1h+B\big)+O\big(h^2\log\tfrac1h\big),\qquad A=\frac{(1+z)^2(1+z^{-2})}2,
```

```math
B=\frac{(1+z)^2}2\Big[(1+z^{-2})\log\frac4{1+z}+(2z^{-2}-1)\log z+\frac6z-1-z^{-2}\Big].
```

Hence, as $`\eta\to0^+`$ with $`\mathcal L=\log(1/\eta)`$,

```math
\operatorname{Im}F=\eta\big(\tfrac A2\mathcal L^2+B\mathcal L+O(1)\big),\qquad F(z,0)-\operatorname{Re}F=\tfrac\pi2\,\eta\,(A\mathcal L+B)+o(\eta).
```

So in this limit ($`\rho\to0`$ at fixed $`\eta`$, then $`\eta\to0`$) the error of the regulator is of order $`\eta\log^2(1/\eta)`$, imaginary at
leading order, and larger than $`O(\eta)`$.
- The leading term sets in late. At $`z=1`$, $`\eta=0.01`$, it is 41 per cent of $`\operatorname{Im}F`$, so the term in $`B`$ matters in practice.
- Nothing uniform in $`\rho`$ is claimed. At fixed $`\varepsilon`$ with $`\rho\to0`$, $`\eta\to\infty`$ and $`F`$ does not give the right
  coefficient ([examples/README](../examples/README.md), "Large regulator ratio").

*Where it comes from.* The two ends $`t\to0`$ and $`t\to\tfrac12`$. The first gives the logarithm, from the ends of the $`q`$
integral at $`q\sim(1+z)h/4`$ and $`1-q\sim(1+z)h/(4z)`$. The second adds $`2(1+z)^2/z`$ to $`B`$. The derivation is in
[examples/README](../examples/README.md) ("Low spectral edge") and `regulator_spectral_edge.certify_edge_coefficients`.

**5. The upper end and the interior cusp.** For fixed $`z\ne1`$, with $`\Delta=H_+-H_-`$,

```math
\sigma_z(h)\simeq\frac{8}{3\Delta\sqrt{H_+}}\sqrt{H_+-h}\quad(h\to H_+),\qquad
\sigma_z(H_-)-\sigma_z(h)\simeq\frac{8}{3\Delta\sqrt{H_-}}\sqrt{H_--h}\quad(h\to H_-^-),
```

with no square-root term just above $`H_-`$. At $`z=1`$ the two merge at $`h=\tfrac14`$, and
$`\sigma_1(h)\simeq2\log3\,/\sqrt{\tfrac14-h}`$. With $`\Delta\to0`$ at fixed $`\xi=(H_+-h)/\Delta`$, $`\sqrt\Delta\,\sigma_z`$ tends to
an explicit profile that joins the two laws ([examples/README](../examples/README.md), "Upper spectral edge").

**6. High moments.** $`\int(h/H_+)^n\sigma_z\,dh`$ falls like $`n^{-3/2}`$ for $`z\ne1`$ and like $`n^{-1/2}`$ at $`z=1`$. With
$`\lambda=n\Delta/H_+`$ fixed, $`\sqrt n`$ times the moment tends to

```math
G(\lambda)=\frac{\sqrt\pi}4\int_0^1\frac{e^{-\lambda u}\,du}{q_0(1-q_0)},\quad q_0=\frac34-\frac u2,\qquad G(0)=\sqrt\pi\log3,\quad \lambda G(\lambda)\to\frac{4\sqrt\pi}3 .
```

## What is and is not new

- Positivity of this kind is known. Many Feynman integrals are completely monotone or Stieltjes functions of their
  kinematic variables and masses (Henn and Raman, arXiv:2407.05755; Ditsch, Henn and Raman, arXiv:2512.18499; Brochet
  and others, arXiv:2609.37536, under a condition on the propagator powers and the dimension; references 92 to 94).
  Whether statement 1 follows from that condition has not been checked: the kernel here is a limit, and the integral
  has a numerator.
- The explicit density at the cusp, its three singular points and the rate $`\eta\log^2(1/\eta)`$ were not found in a brief
  search. That is not evidence that they are new.
- The bounds in 3 are the standard first bounds of Padé type for a Stieltjes function: the lower one uses two moments at
  infinity, the upper one a moment at each end.

## Checks

- The examples named above, all in `examples.run_suite`. They compare the density with the folded quadrature, the four
  moments, the coefficients in 4 and 5, and the crossover in 6.
- *The bounds for $`\zeta>0`$* (criterion registered first: $`F`$ strictly inside, $`z=0.5,1,2,5,50`$, $`\zeta`$ from $`10^{-6}`$ to
  $`10^6`$). The first run failed at seven of the 45 points, all with $`\zeta\ge3\times10^4`$. There the gap to the lower bound is between
  $`10^{-11}`$ and $`10^{-15}`$ relative, less than the error of the double-precision quadrature. An independent evaluation at 30
  digits is strictly inside at all 45.
- An internal review re-derived statements 1 to 3 and the step from $`\sigma_z`$ to $`F`$ in 4. It did not re-derive the
  coefficients in 4 to 6, and checked them numerically with its own density (the crossover profile to $`2.4\times10^{-5}`$).
