"""The twisted cohomology of the frozen-loop integral, and the double pole on a basis of it.

docs/GATE_6_PROOF.md, "The target in twisted homology". Condition 2 of Gate 6 is a statement in twisted
homology. Two facts about the Baikov form of the integral are computed here.

1. Dimension. In Baikov variables z_i = x0i^2 (loop momentum l = x0 - x1, q_i = x_i - x1, l.q_i =
   (z_1 + q_i^2 - z_i)/2), the integral in D = 4 + 2 eta dimensions is, up to a constant,

       int d^4 z  G(z)^gamma  prod_i z_i^beta_i,      G = Gram(l, q_2, q_3, q_4),  gamma = (D - 5)/2,

   with beta = (-1-p, -1+p, -1-p, -1+p) for the weight z^p. The number of critical points of
   gamma log G + sum beta_i log z_i on {G prod z_i != 0} is 3 (`critical_point_count`): the signed Euler
   characteristic of that set, and the number of master integrals of the massless box. It equals the
   dimension of the twisted cohomology when the exponents are non-resonant (Huh; Bitoun, Bogner, Klausen and
   Panzer for Feynman integrals). The count alone does not show that: it is also 3 at eta = 0 and at p = 0,
   where the exponents are resonant. For the exponents of z^p, non-resonance holds when p and eta are not
   integers. In the Lee-Pomeransky form the GKZ facet values are nu_i = 1 +- p, |nu| - D/2 = 2 - eta and
   D/2 - nu_i - nu_(i+1) = eta; the normalised volume is 3; and U + F is Newton non-degenerate for S, T > 0
   (an internal review's computation). The relation beta_1 + beta_2 = -2 is what makes the last facet value
   exactly eta, so the resonance sits at eta = 0. G restricted to {z_i = z_(i+1) = 0} is a perfect square:
   the quadric is tangent to those planes along the images of the edges.

2. The double pole for every power. With the Euclidean one-fold Mellin-Barnes representation of the box with
   indices nu = (1+q, 1-q, 1+q, 1-q) (x13^2 = S, x24^2 = T, |nu| = 4),

       I = pi^(D/2) / (prod Gamma(nu_i) Gamma(D - |nu|)) (1/2 pi i) int dw Gamma(-w) Gamma(lam + w)
           Gamma(nu1 - lam - w) Gamma(nu3 - lam - w) Gamma(nu2 + w) Gamma(nu4 + w) T^w S^(-lam-w),

   lam = |nu| - D/2, the only pair of left and right poles that pinches as eta -> 0 is w = q - 1 and
   w = q - 1 + eta, both double. Its residue gives

       eta^2 (S/T)^q I  ->  4 pi^2 M[z^q] / (S T),      M[z^q] = sin(pi q) / (pi q),

   the same normalisation for every q (the function is entire in q; at the nonzero integers both sides
   vanish). The Lorentzian period equals this function on the strip |Re q| < eta, so this is its continuation.

3. The forms z^(p-1) w, z^p w, z^(p+1) w are independent (`power_basis_determinant`, for p + eta not an
   integer). By item 1 they are a basis for p, eta not integers. So the double pole of the analytically
   continued Lorentzian period is 4 M[z^q] for the three weights of a basis. For q = p +- 1 this goes beyond
   Theorem G, whose class of weights does not contain them (their Lorentzian integrals diverge), but it is
   still an identity of numbers, weight by weight. It does not extend by linearity to other classes: 4 M[F]
   is defined for forms F(z) w only, not as a functional on cohomology, and the coefficients of a class in
   this basis must be regular at eta = 0. They are for z^(p+2) w and (z1/z3) z^p w (checked numerically by
   an internal review), but this is not proved.

What this does not give: a statement about classes. That needs (i) a frame of cycles that stays a basis at
eta = 0, where the exponents on the collinear (edge) divisors become integers (the facet value eta of item 1).
The frame of local solutions in `power_basis_determinant` degenerates there: its determinant over the product
of row norms is proportional to eta. It also needs (ii) the tube over the geometric cycle as a twisted cycle
for eta != 0, which it is not; and (iii) a map from the position-space chains of GATE_6_PROOF to this Baikov
space, by integrating out the transverse directions, which is not addressed here. All three are open.
"""
from __future__ import annotations

import mpmath as mp
import sympy as sp


def baikov_gram(s, t):
    """G = Gram(l, q2, q3, q4) in the Baikov variables z1..z4 of the light-like square (x13^2 = s, x24^2 = t)."""
    z = sp.symbols("z1:5")
    qq = {(2, 2): 0, (4, 4): 0, (3, 3): s, (2, 3): s / 2, (2, 4): -t / 2, (3, 4): s / 2}
    qsq = {2: 0, 3: s, 4: 0}
    lq = {i: (z[0] + qsq[i] - z[i - 1]) / 2 for i in (2, 3, 4)}
    rows = [[z[0], lq[2], lq[3], lq[4]]]
    for i in (2, 3, 4):
        rows.append([lq[i]] + [qq[(min(i, j), max(i, j))] for j in (2, 3, 4)])
    return sp.expand(sp.Matrix(rows).det()), z


def critical_point_count(gamma, beta, s=sp.Rational(-11, 10), t=sp.Rational(-29, 10)) -> int:
    """Number of critical points of gamma log G + sum beta_i log z_i on {G prod z_i != 0} (exact rationals).

    The ideal of the critical equations gamma z_i dG/dz_i + beta_i G = 0 is saturated by w G z1 z2 z3 z4 = 1;
    the count is the degree of the univariate polynomial in z4 of a lex Groebner basis (shape position holds
    for generic exponents)."""
    G, z = baikov_gram(s, t)
    w = sp.Symbol("w")
    eqs = [sp.expand(gamma * z[i] * sp.diff(G, z[i]) + beta[i] * G) for i in range(4)]
    eqs.append(sp.expand(w * G * z[0] * z[1] * z[2] * z[3] - 1))
    lex = sp.groebner(eqs, w, *z, order="lex")
    if list(lex.exprs) == [1]:
        return 0
    uni = [g for g in lex.exprs if g.free_symbols <= {z[3]}]
    return int(sp.degree(uni[0], z[3]))


def _gammas(q, eta):
    lam = 2 - eta
    left = (lam, 1 - q, 1 - q)                  # Gamma(a + w): poles at w = -a - n
    right = (0, q - 1 + eta, q - 1 + eta)       # Gamma(a - w): poles at w = a + n
    return left, right, lam


def box_power_period(q, eta, S=mp.mpf("2.9"), T=mp.mpf("1.1")):
    """(S/T)^q times the Euclidean box with indices (1+q, 1-q, 1+q, 1-q) in D = 4 + 2 eta, from the
    Mellin-Barnes line Re w = Re q - 1 + eta/2 (between the two pinching poles), with the poles that lie on
    the wrong side of the straight line added back as residues. Use at 25 digits or more."""
    q, eta, S, T = mp.mpmathify(q), mp.mpf(eta), mp.mpf(S), mp.mpf(T)
    left, right, lam = _gammas(q, eta)

    def f(w):
        v = mp.mpf(1)
        for a in left:
            v *= mp.gamma(a + w)
        for a in right:
            v *= mp.gamma(a - w)
        return v * T ** w * S ** (-lam - w)

    def residue(w0):
        r = mp.mpf("1e-8")
        return mp.quad(lambda th: f(w0 + r * mp.expj(th)) * r * mp.expj(th),
                       [0, mp.pi / 2, mp.pi, 3 * mp.pi / 2, 2 * mp.pi]) / (2 * mp.pi)

    c, y0 = mp.re(q) - 1 + eta / 2, mp.im(q)
    pts = sorted(set([-mp.inf, mp.inf, mp.mpf(-8), mp.mpf(8)] + [y0 + k * eta for k in (-30, -10, -3, -1, 0, 1, 3, 10, 30)]))
    val = mp.quad(lambda y: f(c + 1j * y), pts) / (2 * mp.pi)
    seen = []
    for poles, side in ((right, -1), (left, +1)):
        for a in poles:
            for n in range(8):
                w0 = a + n if side < 0 else -a - n
                wrong = mp.re(w0) < c if side < 0 else mp.re(w0) > c
                if wrong and all(abs(w0 - s_) > 1e-15 for s_ in seen):
                    seen.append(w0)
                    val += side * residue(w0)
    D = 4 + 2 * eta
    pref = mp.pi ** (D / 2) / (mp.gamma(1 + q) ** 2 * mp.gamma(1 - q) ** 2 * mp.gamma(2 * eta)) * (S / T) ** q
    return pref * val


def double_pole_ratio(q, etas=("4e-3", "2e-3", "1e-3", "5e-4"), S="2.9", T="1.1", dps: int = 30):
    """lim eta^2 (S/T)^q I / (4 pi^2 M[z^q] / (S T)), Richardson-extrapolated from the given eta; 1 if the
    double pole is 4 M[z^q] in the normalisation of q = 0."""
    with mp.workdps(dps):
        S, T, q = mp.mpf(S), mp.mpf(T), mp.mpmathify(q)
        es = [mp.mpf(e) for e in etas]
        vals = [e ** 2 * box_power_period(q, e, S, T) for e in es]
        A = mp.matrix([[e ** k for k in range(len(es))] for e in es])
        a0 = mp.lu_solve(A, mp.matrix(vals))[0]
        return complex(a0 / (4 * mp.pi ** 2 * mp.sin(mp.pi * q) / (mp.pi * q) / (S * T)))


def _components(q, eta, x, N):
    """Right-closed residue sums: (A, B, C) with the period = pref S^-lam (A + x^(q-1+eta) (B + C log x))."""
    lam = 2 - eta
    A = mp.mpf(0)
    for n in range(N):
        A += (-1) ** n / mp.factorial(n) * mp.gamma(lam + n) * mp.gamma(q - 1 + eta - n) ** 2 * mp.gamma(1 - q + n) ** 2 * x ** n
    B = C = mp.mpf(0)
    for n in range(N):
        w0 = q - 1 + eta + n
        h = mp.gamma(-w0) * mp.gamma(lam + w0) * mp.gamma(1 - q + w0) ** 2 * x ** n / mp.factorial(n) ** 2
        B -= h * (-mp.digamma(-w0) + mp.digamma(lam + w0) + 2 * mp.digamma(1 - q + w0) - 2 * mp.digamma(n + 1))
        C -= h
    return A, B, C


def power_basis_determinant(p=mp.mpc("0.13", "0.07"), eta="1e-3", x=None, N: int = 150, dps: int = 60) -> dict:
    """Independence of z^(p-1) w, z^p w, z^(p+1) w in twisted cohomology.

    Closing the contour to the right splits each period into an analytic part A, and x^(p-1+eta) times
    (B + C log x) after the shift x^(q-p). A relation with coefficients rational in x = T/S would make the
    3x3 matrix of these parts singular (the split needs p + eta not an integer). Returns its determinant, the
    determinant divided by the product of the row norms (scale-free in the rows; the column norms grow like
    eta^-3 and are not a useful scale; this ratio is proportional to eta, the frame degenerating at eta = 0),
    and the relative change between `dps` and `dps // 2` digits (an exactly vanishing determinant would be
    rounding noise and would change completely)."""
    out = []
    for d in (dps, dps // 2):
        with mp.workdps(d):
            pp, e = mp.mpmathify(p), mp.mpf(eta)
            xx = mp.mpf(x) if x is not None else mp.mpf("1.1") / mp.mpf("2.9")
            cols = []
            for k in (-1, 0, 1):
                A, B, C = _components(pp + k, e, xx, N)
                cols.append([A, B * xx ** k, C * xx ** k])
            M = mp.matrix([[cols[j][i] for j in range(3)] for i in range(3)])
            rows = mp.mpf(1)
            for i in range(3):
                rows *= mp.sqrt(sum(abs(M[i, j]) ** 2 for j in range(3)))
            out.append((mp.det(M), rows))
    (d1, r1), (d2, _) = out
    with mp.workdps(dps):
        return {"det": complex(d1), "det_over_rows": float(abs(d1) / r1),
                "precision_change": float(abs(d1 - d2) / abs(d1))}
