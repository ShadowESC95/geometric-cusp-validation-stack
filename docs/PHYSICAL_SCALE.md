# The physical scale of the results

This page says how the repository's numbers become physical ones. Nothing in it is new: every statement is a
known result. The coefficients $`4`$, $`-4\pi^2/3`$, $`44\pi^4/45`$ are the known values, which the repository
reproduces as circle means of the published functions; the checks here compare transcriptions of the literature
with them (`geocusp.physical_scale`, `tests/test_physical_scale.py`; run 29, criteria fixed before it, internal
review 22). It is not part of Gate 6.

## 1. Units

- The work uses natural units ($`\hbar=c=1`$), and in practice it is dimensionless. The integrals are homogeneous
  in the invariants, so only their ratio matters: most of the code sets $`s=-1`$, $`t=-T`$.
- The regulator is $`D=4+2\eta`$; $`\eta`$ plays the role of the usual $`-\varepsilon`$ in $`D=4-2\varepsilon`$.
- The results are pure numbers: the double pole $`4M[F]`$, the circle means $`M[F]`$, and the coefficients
  $`\Gamma^{(1)}=4`$, $`\Gamma^{(2)}=-4\pi^2/3`$, $`\Gamma^{(3)}=44\pi^4/45`$. They have no SI unit, so there is
  nothing to convert. They become physical through a coupling and an energy scale.

## 2. The coupling

The coefficients are those of the standard expansion

```math
\Gamma_{\rm cusp}=4g^2-8\zeta_2\,g^4+88\zeta_4\,g^6-\dots,\qquad g^2=\frac{\lambda}{16\pi^2}=\frac{g_{\rm YM}^2N}{16\pi^2}=\frac{N\alpha_s}{4\pi},
```

since $`8\zeta_2=4\pi^2/3`$ and $`88\zeta_4=44\pi^4/45`$.

- In the planar limit the function is fixed at every coupling by the integral equation of Beisert, Eden and
  Staudacher, which rests on integrability. At strong coupling, in this normalisation,
  $`\Gamma_{\rm cusp}=2g-\tfrac{3\ln2}{2\pi}+O(1/g)`$ (Basso, Korchemsky and Kotański), with leading term
  $`\sqrt\lambda/(2\pi)`$. The leading term comes from a classical string in $`AdS_5`$, the next from the string's
  one-loop fluctuations.
- For four gluons the string worldsheet ends on a light-like quadrilateral, the same contour as here, and its
  divergences carry this $`\Gamma_{\rm cusp}`$ (Alday and Maldacena). The repository works at the weak-coupling end.
- Some papers use $`f=2\Gamma_{\rm cusp}`$, whose strong-coupling limit is $`\sqrt\lambda/\pi`$.

## 3. QCD

N=4 super-Yang–Mills is not the theory of nature. In QCD, with
$`\Gamma_{\rm cusp}=\sum_n\Gamma_n(\alpha_s/4\pi)^{n+1}`$ and $`C_R`$ the Casimir of the Wilson lines ($`C_F`$ for
quarks, $`C_A`$ for gluons),

```math
\begin{aligned}
\Gamma_0&=4C_R,\qquad
\Gamma_1=4C_R\Big[\Big(\tfrac{67}{9}-\tfrac{\pi^2}{3}\Big)C_A-\tfrac{20}{9}T_Fn_f\Big],\\
\Gamma_2&=4C_R\Big[C_A^2\Big(\tfrac{245}{6}-\tfrac{134\pi^2}{27}+\tfrac{11\pi^4}{45}+\tfrac{22\zeta_3}{3}\Big)
+C_AT_Fn_f\Big(-\tfrac{418}{27}+\tfrac{40\pi^2}{27}-\tfrac{56\zeta_3}{3}\Big)
+C_FT_Fn_f\big(-\tfrac{55}{3}+16\zeta_3\big)-\tfrac{16}{27}T_F^2n_f^2\Big]
\end{aligned}
```

(Korchemsky and Radyushkin at two loops; Moch, Vermaseren and Vogt at three; Grozin, Henn, Korchemsky and
Marquard for the dependence on the angle).

- **P1, a check that could fail.** The parts of highest transcendental weight, at $`C_R=C_A=N`$ and written in
  $`g^2=N\alpha_s/(4\pi)`$, are exactly $`4`$, $`-4\pi^2/3`$, $`44\pi^4/45`$. This is the maximal-transcendentality
  correspondence (Kotikov, Lipatov, Onishchenko and Velizhanin, who obtained the N=4 three-loop value this way from
  the result of Moch, Vermaseren and Vogt). Here it checks the transcription, in exact arithmetic; it catches
  errors in the $`\pi^2`$ and $`\pi^4`$ terms. Passed.
- **P2, a check that could fail.** For quarks in SU(3) with $`n_f=5`$:
  $`(\Gamma_0,\Gamma_1,\Gamma_2)=(5.333,\,36.84,\,239.2)`$, in agreement with the numerical form
  $`1174.898-183.187\,n_f-0.790\,n_f^2`$ that Moch, Vermaseren and Vogt give for the three-loop term. It catches
  errors in the lower-weight terms. Passed.
- **P3, consistency.** $`C_R`$ enters only as an overall factor, so quark and gluon cusps differ by $`C_F/C_A`$
  through three loops (Casimir scaling). In the code this holds by construction of the formula as transcribed;
  the criteria had listed it as a check that could fail. It is broken at four loops by quartic Casimirs (Henn,
  Korchemsky and Mistlberger).

## 4. From the cusp coefficient to a physical suppression

For a form factor (two external lines) with a gauge boson of mass $`M`$, the leading double logarithm is

```math
\ln F\simeq-\frac{\Gamma^{(1)}}{4}\,C\,\frac{\alpha}{4\pi}\,\ln^2\frac{Q^2}{M^2},\qquad \Gamma^{(1)}=4,
```

with $`C`$ the charge or colour factor and $`Q`$ the energy of the process.

- **With dimensional regularisation** the same form factor has the double pole
  $`-(\Gamma^{(1)}/2)\,C\,(\alpha/4\pi)/\varepsilon^2`$: the coefficient of $`\ln^2M^2`$ is half the double pole.
  This is the textbook one-loop result. The repository's lemma for a uniform mass (GATE_6_BOUNDS section 4) gives
  the same relation for the box with all propagators massive; here only the gauge boson is massive, so that lemma
  does not apply as stated.
  - **P5, normalisation guard.** The test checks that the code uses this normalisation. It holds by construction.
  - **P5′, a check that could fail** (registered after review 22, before it was run). The scalar triangle with
    massless external legs and one massive exchanged boson,
    $`T(m)=\int dx\,dy\,/\,(xy+(1-x-y)m)`$ over the simplex with $`m=M^2/Q^2`$, equals
    $`\pi^2/6-\operatorname{Li}_2(1-1/m)=\tfrac12\ln^2(1/m)+\pi^2/3+O(m\ln^2m)`$. The massless triangle has
    coefficient 1 at $`1/\varepsilon^2`$, so the $`\tfrac12`$ is "half the double pole".
    - The two-dimensional quadrature agrees with the closed form to 30 digits. Passed.
    - The fitted coefficient of $`\ln^2`$ is $`0.4999999955`$ and that of $`\ln`$ is $`2\times10^{-7}`$. Both passed.
    - The constant failed: it came out $`2.9\times10^{-6}`$ below $`\pi^2/3`$, against a registered tolerance
      of $`10^{-6}`$. The remainder $`O(m\ln^2m)`$, about $`3\times10^{-6}`$ at $`m=10^{-8}`$, was not allowed for
      when the tolerance was set. It was not retuned. The constant follows from the asymptotic expansion of
      $`\operatorname{Li}_2`$, not from this check.
- **P4, consistency.** Denner and Pozzorini (eq. 3.7) give, per external leg,
  $`-\tfrac12C^{\rm ew}\,\tfrac{\alpha}{4\pi}\ln^2(s/M_W^2)`$, with $`C^{\rm ew}=(Y/2)^2/c_W^2+C/s_W^2`$ (eq. B.10).
  For a left-handed lepton doublet this is $`(1+2c_W^2)/(4s_W^2c_W^2)`$ (eq. B.16); checked exactly.

**The example.** A two-leg amplitude with external left-handed leptons, with the inputs of the Particle Data
Group 2024 (review 10): $`\hat\alpha(M_Z)^{-1}=127.930`$ and $`\hat s_Z^2=0.23129`$ in the
$`\overline{\rm MS}`$ scheme, and $`M_W=80.3692`$ GeV (its eq. 10.62, the average without CDF II; its updated
average, eq. 10.63, 80.360 GeV, changes no digit). Then $`C^{\rm ew}=3.568`$:

| $`Q`$ | exponent | factor | amplitude suppression |
| --- | --- | --- | --- |
| 250 GeV | $`-0.011`$ | 0.989 | 1.1 % |
| 1 TeV | $`-0.056`$ | 0.945 | 5.5 % |
| 3 TeV | $`-0.116`$ | 0.890 | 11 % |

The factor multiplies the amplitude. A cross-section gets its square: about 2.3 %, 10.7 % and 21 % lower.

This is the leading soft-collinear term of a two-leg form factor, exponentiated (Denner and Pozzorini give one
loop). Omitted:
- the $`Z`$-mass term;
- the photon term;
- single logarithms, which are often of opposite sign and as large;
- the running of the coupling;
- real $`W`$ and $`Z`$ emission;
- process-dependent terms.

A real process has more external legs, each contributing $`-\tfrac12C^{\rm ew}(\alpha/4\pi)\ln^2(s/M_W^2)`$. The
choice of $`\alpha`$ and $`s_W^2`$ is beyond this accuracy: with Denner and Pozzorini's own inputs
($`\alpha=1/137.036`$, on-shell $`s_W^2`$) the amplitude suppressions are 1.1 %, 5.3 % and 10.6 %. For comparison,
Denner and Pozzorini quote $`-9.6`$ % from the double and $`+13.8`$ % from the single logarithms in the
$`e^+e^-\to\mu^+\mu^-`$ cross-section at 1 TeV. Logarithms of this kind are why electroweak corrections grow
with energy and matter for TeV-scale processes at the LHC.

In SI units: $`1\ \text{GeV}=1.602\times10^{-10}`$ J, and cross-sections are quoted in barns,
$`1\ \text{b}=10^{-28}\ \text{m}^2`$ (usually pb or fb). The suppression itself is a ratio and has no unit.

## 5. Not part of Gate 6: entropy

Entropy, horizons and temperature do not appear in the cusp calculation, which is about vacuum scattering in
flat spacetime. One route where entropy enters for real, and uses a related quantity, the cusp anomalous
dimension at finite angle, is left as an exploratory item.

- **Known.** Infrared divergences mean that every scattering emits unobserved soft gauge bosons. Tracing them out
  leaves the hard particles in a mixed state, whose entropy grows like the logarithm of the detector's energy
  resolution (Carney, Chaurette, Neuenfeld and Semenoff, arXiv:1706.03782).
- **Not done.** Computing that entropy for the hard particles of this problem.
  - Its logarithmic coefficient is the soft exponent: the one-loop cusp anomalous dimension at finite angle, for
    massive charges.
  - The light-like limit of that exponent is a collinear divergence, whose coefficient is the
    $`\Gamma_{\rm cusp}`$ multiplying the double pole proved here.
  - Carney et al. treat QED with massive charges, and gravity. For massless non-abelian particles, as here, the
    construction does not apply as it stands.
  - No claim is made.

## Checks

- P1 to P5, P5′ and the example are in `tests/test_physical_scale.py`. P3 and P5 hold by construction of the
  code; they guard its normalisation.
- P1, P2, P4 and the example passed on the first run. P5′ was added after review 22. It passed except for its
  constant, which failed the registered tolerance (above).
- The formulas of section 3 and the electroweak normalisation were read from the sources before the criteria
  were written. The electroweak inputs were first written from memory (1/127.95, 0.23122, 80.37 GeV) and then
  corrected against the review before the example was quoted. The digits of the table did not change.
