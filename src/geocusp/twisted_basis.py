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
   the quadric is tangent to those planes along the images of the edges. For the Baikov space itself the dimension
   is proved directly (GATE_6_PROOF, part 11, Proposition K): for 2 eta not an integer and every p, the cohomology
   is concentrated in degree 4 and has dimension chi = 3, because the local system is acyclic near the hyperplane at
   infinity, whose monodromy is exp(-4 pi i eta) (`infinity_vanishing_data`). The fibres {G = c} of the torus have
   chi = -7, and -6 at each nonzero critical value of G on the coordinate subspaces (`fibre_critical_count`; part 15,
   E6).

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

The Baikov frame (GATE_6_PROOF, "The Baikov frame"; the three things a statement about classes needs).

(iii) The map. Lemma P's reduced space Z = {(x_par, sigma)} is this Baikov space: z_i = (x_par - x_i)^2 - sigma is a
   polynomial isomorphism with constant Jacobian, and G = -T(T+1) sigma/4 (s = -1, t = -T). So the reduced chains of
   Lemma P are twisted chains here, and pi_* K, the position-space chain, is the lift of a Baikov chain (Theorem L);
   the cycle is K + F_0, and F_0 (in beta = 0, where every holomorphic form vanishes) is not covered by Lemma P's
   statement (`baikov_map_identities`).
(ii) The tube. The torus is not a twisted cycle for eta != 0; T(eta) = (e^(2 pi i eta) - 1)^2 times the regularised
   corner chain is (at a near end; at a far end (e^(4 pi i eta) - 1)(e^(2 pi i eta) - 1) times it, equal at eta = 0 to
   the two corner tori). It equals the torus at eta = 0, and is locally finite, not compact, for eta != 0.
(i) The frame at eta = 0. The determinant over the row norms of the frame of local solutions is proportional to eta;
   that frame is not holomorphic in eta, so this tests nothing either way (`renormalised_local_frame`: renormalised,
   the limit is 0.54, which tests nothing either). z^(p-1) w, z^p w, z^(p+1) w do not stay a basis: at eta = 0 they span
   one class, with exact relations (integration by parts over a finite field, `ibp_window`) that annihilate the tube's
   periods. So no frame of cycles holomorphic in eta (with bounded periods against the window forms) has an invertible
   period matrix against them at eta = 0, and at the double pole the identities 4 M[z^q] for q = p - 1, p, p + 1 are
   one identity, because the Lorentzian periods of window forms have at most a double pole (`window_pole_order`). The drop
   in rank at eta = 0 is 2, and it occurs only for the z^p family, where the four edge facets and the facet at
   infinity are resonant together: for no other resonance pattern computed (all that can occur, up to the
   reflections 1 <-> 3 and 2 <-> 4, at one point).
Why (Proposition S, `stabiliser_generators`, `stabiliser_checks`): at D = 4 the conformal Killing fields vanishing at the
   four corners form a 3-dimensional abelian algebra preserving z and w, and w = P^-1 dlog z ^ dlog u1 ^ dlog u2 ^ dlog u3
   with P constant, so F(z) w = d(P^-1 Fcal(z) dlog u1 ^ dlog u2 ^ dlog u3) off {z = -1}, Fcal' = F/z. A compact cycle
   on which Fcal is single-valued sees F only through Fcal over z = -1; M[F] = (Fcal(e^(i pi)) - Fcal(e^(-i pi)))/(2 pi i).
   ({z = -1} is the union of the light cones of the two points null-separated from the four corners.)

The hard-region cycle (GATE_6_PROOF, part 13; `hard_region_functional`, `hard_region_part`, `hard_region_check`). The
   holomorphic families of compact cycles form a free lattice of rank 3 whose reduction embeds in the cycles at
   eta = 0 and is annihilated by the torsion, so H^4 at eta = 0 has dimension at least 5 (Lemma L). The part of each
   period single-valued at t = 0 after a common factor (the residues at w = k) is sigma_A times the period of one such
   family e_A, and has at most a simple pole for every form; its eta^-1 coefficient is a functional on H^4 at eta = 0 that, among the
   window's classes, sees only Phi0 = z1 z2 z^p w (Lemma A). So Phi0 is not exact at eta = 0 (Proposition Phi), and the
   class identity of condition 2 follows from one hypothesis on the tube families (Theorem C; weight z^p, spacelike
   diagonals, in the Baikov space).

The half-integers (GATE_6_PROOF, part 14; `half_integer_data`, `character_sum`, `reciprocal_l_function`,
   `l_function_weights`). At eta in 1/2 + Z the twist of G is trivial. For p not in Z a Gysin sequence, the extension
   of the local system across infinity, and the local analysis at the edges (tacnodes, mu nu = 1) and at the corners
   (a quadratic cone tangent to two planes) show that the cohomology is concentrated in degree 4 with dimension 3
   (Proposition K'); the three classes are residues at infinity. Checked over finite fields (Grothendieck-Lefschetz):
   the character sums over Gbar minus the four planes vanish, and the reciprocal L-function of the cone at infinity
   is a cubic of weight 2.

The integers (GATE_6_PROOF, part 15; `integer_eta_data`, `integer_eta_fit`). At eta in Z the twist of G is -1, and
   the double cover w^2 = 16 G removes it. Its closure is a smooth quadric in P^5 whose boundary fails to have normal
   crossings only at the edges, the corners and the vertex at infinity. The local analysis there gives H^1 = 0,
   dim H^2 <= 1 and 5 <= dim H^4 <= 20 (Proposition M). Over finite fields the sums take the form of
   (h^2, h^3, h^4) = (1, 3, 5) at every registered point, which is conjectured.
"""
from __future__ import annotations

import math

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


def fibre_critical_count(u, c, s=sp.Rational(-11, 10), t=sp.Rational(-29, 10)) -> int:
    """Number of critical points of sum u_i log z_i on the fibre Q_c = {G = c} cap (C*)^4 (exact rationals).

    Q_c is smooth for every c (G has no critical point on C^4) and very affine, so for generic u the count is
    -chi(Q_c) (Huh 2013); for a particular u it is at most that (GATE_6_PROOF part 15, E6). The Lagrange equations
    u_i = lam z_i dG/dz_i, G = c are saturated by w lam z1 z2 z3 z4 = 1. The count is the degree of the univariate
    polynomial in z4 of a lex Groebner basis, returned only if the basis is in shape position (each other generator
    linear in its own variable with constant leading coefficient) and that polynomial is squarefree, so that it is
    the number of distinct points. ValueError means only that this certificate is not available, not that the
    count is wrong."""
    u = [sp.Rational(x) for x in u]
    c, s, t = sp.Rational(c), sp.Rational(s), sp.Rational(t)
    G, z = baikov_gram(s, t)
    lam, w = sp.symbols("lam w")
    eqs = [sp.expand(u[i] - lam * z[i] * sp.diff(G, z[i])) for i in range(4)] + [sp.expand(G - c)]
    eqs.append(sp.expand(w * lam * z[0] * z[1] * z[2] * z[3] - 1))
    gens = (w, lam, *z)
    exprs = list(sp.groebner(eqs, *gens, order="lex").exprs)
    if exprs == [1]:
        return 0
    uni = [g for g in exprs if g.free_symbols <= {z[3]}]
    if len(uni) != 1 or len(exprs) != len(gens):
        raise ValueError("not in shape position")
    for k, v in enumerate(gens[:-1]):
        lead = [g for g in exprs if v in g.free_symbols and not (g.free_symbols & set(gens[:k]))]
        if len(lead) != 1 or sp.degree(lead[0], v) != 1 or sp.Poly(lead[0], v).LC().free_symbols:
            raise ValueError(f"not in shape position at {v}")
    p = sp.Poly(uni[0], z[3])
    if sp.degree(sp.gcd(p, p.diff(z[3]))) != 0:
        raise ValueError("eliminant not squarefree")
    return int(p.degree())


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


# ---------------------------------------------------------------------------------------------------------------
# The Baikov frame (GATE_6_PROOF, "The Baikov frame"): the map from the reduced space of Lemma P, the local frame
# renormalised, and integration by parts over a finite field at eta = 0.

def baikov_map_identities() -> dict:
    """Lemma P's reduced space Z = {(x_par, sigma)} is the Baikov space (exact, sympy).

    Square of `twisted_cycle._square_vectors` (x2 = 0, s = x13^2 = -1, t = x24^2 = -T, mostly-minus metric), x_par =
    alpha p1 + beta p2 + kappa e1, z_i = (x_par - x_i)^2 - sigma (= x0i^2 - mu in D dimensions, sigma = nu^2 + mu).
    Returns: whether z_i - z_1 is linear; the Jacobian of (alpha, beta, kappa, sigma) -> z (c = sqrt(T(T+1)));
    G(z) + T(T+1) sigma/4 (zero: G = Gram(l, q2, q3, q4) = -Gram(q) sigma); the inverse map; the images of the four
    cusps with G there; G on the four planes {z_i = z_(i+1) = 0} (perfect squares: the quadric is tangent to them
    along the images of the edges); and the image of the null line x1 x2."""
    T, c, al, be, ka, si = sp.symbols("T c alpha beta kappa sigma")
    e = [sp.Matrix([1 if i == j else 0 for i in range(4)]) for j in range(4)]
    p1, p2 = (e[0] + e[3]) / 2, -(e[0] - e[3]) / 2
    xs = [-p1, 0 * e[0], p2, T * p1 - T * p2 + c * e[1]]
    md = lambda a, b: a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
    red = lambda ex: sp.expand(sp.expand(ex).subs(c ** 2, T * (T + 1)))
    xpar = al * p1 + be * p2 + ka * e[1]
    z = [red(md(xpar - xi, xpar - xi) - si) for xi in xs]
    G, zs = baikov_gram(sp.Integer(-1), -T)
    out = {"differences_linear": all(sp.Poly(z[i] - z[0], al, be, ka, si).total_degree() <= 1 for i in range(1, 4)),
           "jacobian": sp.factor(red(sp.Matrix([[sp.diff(zi, v) for v in (al, be, ka, si)] for zi in z]).det())),
           "G_minus_prediction": sp.simplify(red(G.subs(dict(zip(zs, z)))) + T * (T + 1) * si / 4)}
    w = sp.symbols("w1:5")
    sol = sp.solve([z[i] - w[i] for i in range(4)], [al, be, ka, si], dict=True)
    out["inverse"] = {str(k): sp.simplify(v) for k, v in sol[0].items()} if len(sol) == 1 else None
    out["cusps"] = [([red(md(xc - xi, xc - xi)) for xi in xs]) for xc in xs]
    out["G_at_cusps"] = [red(G.subs(dict(zip(zs, zc)))) for zc in out["cusps"]]
    out["G_on_edge_planes"] = {f"z{i + 1}=z{(i + 1) % 4 + 1}=0": sp.factor(G.subs({zs[i]: 0, zs[(i + 1) % 4]: 0}))
                               for i in range(4)}
    tt = sp.Symbol("t")
    xl = xs[0] + tt * (xs[1] - xs[0])
    zl = [red(md(xl - xi, xl - xi)) for xi in xs]
    out["null_line_x1x2"] = (zl, red(G.subs(dict(zip(zs, zl)))))
    return out


def renormalised_local_frame(p=mp.mpc("0.13", "0.07"), etas=("1e-3", "1e-4", "1e-5"), x=None, N: int = 150,
                             dps: int = 60) -> dict:
    """The frame of local solutions of `power_basis_determinant`, renormalised so that it has a limit at eta = 0.

    The renormalisation is not holomorphic at eta = 0 (rows rescaled by powers of eta, psi(eta) ~ -1/eta), so the limit
    says nothing about whether the forms stay a basis against cycles holomorphic in eta (they do not: `ibp_window`).

    Rows: f_A = pref A / eta, f_C = eta pref C x^k, f_B = eta pref (B - 2 psi(eta) C) x^k, pref = 1/(Gamma(1+q)^2
    Gamma(1-q)^2 Gamma(2 eta)), q = p + k, k = -1, 0, 1 (the change B -> B - 2 psi(eta) C is a change of frame and keeps
    the determinant). Limits: f_A(0) = 2 (sin pi q/pi q)^2 A_q|_(eta=0), f_C(0) = -2 M[z^q] x^k, f_B(0) = -2 M[z^q] d_q x^k,
    d_q = psi(1+q) - psi(1-q) + 2 gamma_E. Returns det(0), det(0) over the product of the row norms, |det(eta)/det(0) - 1|
    at the given eta, and f_C at the last eta over the tube's period vector (M[z^q] x^k)_k (tends to -2)."""
    with mp.workdps(dps):
        xx = mp.mpf(x) if x is not None else mp.mpf("1.1") / mp.mpf("2.9")
        pp = mp.mpmathify(p)

        def frame(eta):
            eta = mp.mpf(eta)
            M = mp.matrix(3, 3)
            for col, k in enumerate((-1, 0, 1)):
                q = pp + k
                A, B, C = _components(q, eta, xx, N)
                pref = 1 / (mp.gamma(1 + q) ** 2 * mp.gamma(1 - q) ** 2 * mp.gamma(2 * eta))
                M[0, col] = pref * A / eta
                M[1, col] = eta * pref * C * xx ** k
                M[2, col] = eta * pref * (B - 2 * mp.digamma(eta) * C) * xx ** k
            return M

        M0 = mp.matrix(3, 3)
        tube = []
        for col, k in enumerate((-1, 0, 1)):
            q = pp + k
            A0 = mp.fsum((-1) ** n / mp.factorial(n) * mp.gamma(2 + n) * mp.gamma(q - 1 - n) ** 2
                         * mp.gamma(1 - q + n) ** 2 * xx ** n for n in range(N))
            Mq = mp.sin(mp.pi * q) / (mp.pi * q)
            M0[0, col] = 2 * Mq ** 2 * A0
            M0[1, col] = -2 * Mq * xx ** k
            M0[2, col] = -2 * Mq * (mp.digamma(1 + q) - mp.digamma(1 - q) + 2 * mp.euler) * xx ** k
            tube.append(Mq * xx ** k)
        d0 = mp.det(M0)
        rows = mp.fprod(mp.sqrt(mp.fsum(abs(M0[i, j]) ** 2 for j in range(3))) for i in range(3))
        last = frame(etas[-1])
        return {"det0": complex(d0), "det0_over_rows": float(abs(d0) / rows),
                "deviation": [(e, float(abs(mp.det(frame(e)) / d0 - 1))) for e in etas],
                "fC_over_tube": [complex(last[1, j] / tube[j]) for j in range(3)]}


IBP_PRIMES = (2147483647, 4611686018427387847)


def _mod(r, prime):
    from fractions import Fraction
    r = Fraction(r)
    return (r.numerator % prime) * pow(r.denominator % prime, -1, prime) % prime


def _rational_reconstruction(a, m):
    import math
    from fractions import Fraction
    bound = math.isqrt(m // 2)
    r0, r1, s0, s1 = m, a % m, 0, 1
    while r1 > bound:
        k = r0 // r1
        r0, r1, s0, s1 = r1, r0 - k * r1, s1, s0 - k * s1
    if s1 == 0 or abs(s1) > bound:
        return None
    return Fraction(r1 * (1 if s1 > 0 else -1), abs(s1))


def ibp_window(N: int = 3, eta="0", p="1/7", s="-1", t="-17/10", prime: int = IBP_PRIMES[1], nu=None,
               drop_j=None, seed: int = 9, extra=(), forms=None) -> dict:
    """Integration by parts in the Baikov variables over F_prime, in the window n in [-N, N]^4 (needs python-flint).

    Unknowns J(n, m) = int z^n G^(gamma + m) prod z_i^(-nu_i) d^4z for m in {-1, 0}, gamma = eta - 1/2, nu = (1+p, 1-p,
    1+p, 1-p) unless given. Relations: d/dz_j of z^n G^(gamma + m) prod z^(-nu) d^4z for m = 0 and m = 1 (the latter
    written at level 0), and J(n, 0) = sum_k g_k J(n + k, -1) (G = sum_k g_k z^k); only relations all of whose unknowns
    lie in the window. eta is a rational (string) or "random" (a random element of F_prime: generic eta with high
    probability). `extra` lists exponent vectors n whose level-0 coordinates on the non-pivot columns are returned
    (rationals reconstructed; meaningful for the large prime). `forms` maps names to level-0 forms given as
    {exponent n: rational coefficient} (the form z^p z^n w for each n, as in `first_order_forms`); their reduced
    coordinates are returned under "form_residues" (an empty dict means the form is zero modulo the window's relations). The forms of the basis, w_k = J((-k, k, -k, k), 0) for k = -1, 0, 1 (z^(p+k) w up to (t/s)^k), are
    ordered last, so that the reduced row echelon form expresses everything through them where it can.

    Returns the rank of the relations, whether w_-1, w_0, w_1 are independent modulo them, the relations among them
    (rationals reconstructed from F_prime; meaningful for the large prime), and the dimension of the span of the 81
    level-0 forms with n in [-1, 1]^4 modulo the relations, with whether they all reduce to the basis."""
    import itertools
    import random
    from fractions import Fraction

    import flint

    q = prime
    Gs, zs = baikov_gram(sp.Rational(s), sp.Rational(t))
    P = sp.Poly(Gs, *zs)
    g = {tuple(m): _mod(Fraction(int(sp.Rational(cf).p), int(sp.Rational(cf).q)), q) for m, cf in zip(P.monoms(), P.coeffs())}
    if eta == "random":
        eta_q = random.Random(seed).randrange(2, q - 1)
    else:
        eta_q = _mod(Fraction(eta), q)
    gam = (eta_q - _mod(Fraction(1, 2), q)) % q
    pf = Fraction(p)
    nus = [1 + pf, 1 - pf, 1 + pf, 1 - pf] if nu is None else [Fraction(v) for v in nu]
    beta = [(-_mod(v, q)) % q for v in nus]
    box = list(itertools.product(range(-N, N + 1), repeat=4))
    inside = lambda n: all(-N <= a <= N for a in n)
    add = lambda n, k: tuple(a + b for a, b in zip(n, k))
    omega = [(0, (1, -1, 1, -1)), (0, (0, 0, 0, 0)), (0, (-1, 1, -1, 1))]
    cols = [(m, n) for m in (-1, 0) for n in box if (m, n) not in omega]
    cols.sort(key=lambda c: (c[0] != -1, -max(abs(a) for a in c[1]), -sum(abs(a) for a in c[1]), c[1]))
    cols += omega
    index = {c: i for i, c in enumerate(cols)}
    rows = []
    for n in box:
        for j in range(4):
            if drop_j is not None and j == drop_j:
                continue
            nm = tuple(a - (1 if i == j else 0) for i, a in enumerate(n))
            if inside(nm):
                r, ok = {(0, nm): (n[j] + beta[j]) % q}, True
                for k, gk in g.items():
                    if k[j] >= 1:
                        c = add(nm, k)
                        if not inside(c):
                            ok = False
                            break
                        r[(-1, c)] = (r.get((-1, c), 0) + gam * gk * k[j]) % q
                if ok:
                    rows.append(r)
            r, ok = {}, True
            for k, gk in g.items():
                c = add(nm, k)
                if not inside(c):
                    ok = False
                    break
                r[(0, c)] = (r.get((0, c), 0) + gk * (n[j] + beta[j] + (gam + 1) * k[j])) % q
            if ok:
                rows.append(r)
        r, ok = {(0, n): 1}, True
        for k, gk in g.items():
            c = add(n, k)
            if not inside(c):
                ok = False
                break
            r[(-1, c)] = (r.get((-1, c), 0) - gk) % q
        if ok:
            rows.append(r)
    M = flint.nmod_mat(len(rows), len(cols), q)
    for i, r in enumerate(rows):
        for c, v in r.items():
            if v:
                M[i, index[c]] = v
    R, rank = M.rref()
    piv, j = [], 0
    for i in range(rank):
        while R[i, j] == 0:
            j += 1
        piv.append(j)
        j += 1
    pivset = set(piv)
    nonpiv = [c for c in range(len(cols)) if c not in pivset]
    row_of = {c: i for i, c in enumerate(piv)}
    om = [index[c] for c in omega]

    def coords(col):
        if col not in pivset:
            return {col: 1}
        i = row_of[col]
        return {d: (-int(R[i, d])) % q for d in nonpiv if d > col and int(R[i, d])}

    relations = []
    for c in om:
        if c in pivset:
            rel = {cols[c]: Fraction(1)}
            for d, v in coords(c).items():
                rel[cols[d]] = -_rational_reconstruction(v, q) if _rational_reconstruction(v, q) is not None else None
            relations.append(rel)
    inner = [coords(index[(0, n)]) for n in itertools.product((-1, 0, 1), repeat=4)]
    support = sorted(set().union(*[set(v) for v in inner]))
    S = flint.nmod_mat(len(inner), max(len(support), 1), q)
    for i, v in enumerate(inner):
        for d, a in v.items():
            S[i, support.index(d)] = a
    extra_coords, extra_raw = {}, {}
    for n in extra:
        co = coords(index[(0, tuple(n))])
        extra_coords[tuple(n)] = {cols[d]: _rational_reconstruction(v, q) for d, v in co.items()}
        extra_raw[tuple(n)] = {cols[d]: v for d, v in co.items()}
    form_res = {}
    for name, form in (forms or {}).items():
        acc = {}
        for n, cf in form.items():
            col = index.get((0, tuple(n)))
            if col is None:
                raise ValueError("form %s leaves the window at %s" % (name, n))
            for d, v in coords(col).items():
                acc[d] = (acc.get(d, 0) + _mod(cf, q) * v) % q
        form_res[name] = {cols[d]: v for d, v in acc.items() if v}
    return {"rank": rank, "columns": len(cols), "rows": len(rows),
            "basis_independent": all(c not in pivset for c in om), "relations": relations,
            "inner_span": S.rank() if support else 0, "inner_reduce_to_basis": set(support) <= set(om),
            "extra_coordinates": extra_coords, "extra_residues": extra_raw, "form_residues": form_res}


def tube_annihilates(relation: dict, p="1/7", s="-1", t="-17/10"):
    """sum_k a_k (-t/s)^k / (p + k) for a relation sum_k a_k w_k = 0 among w_k = J((-k, k, -k, k), 0): the tube's period
    of w_k is (t/s)^k M[z^(p+k)] times a constant independent of k, and M[z^(p+k)] = (-1)^k sin(pi p)/(pi (p + k)).
    Zero (exactly) if the relation annihilates the tube."""
    from fractions import Fraction
    k_of = {(0, (1, -1, 1, -1)): -1, (0, (0, 0, 0, 0)): 0, (0, (-1, 1, -1, 1)): 1}
    p, s, t = Fraction(p), Fraction(s), Fraction(t)
    return sum(v * (-t / s) ** k_of[c] / (p + k_of[c]) for c, v in relation.items())


# ---------------------------------------------------------------------------------------------------------------
# Why the power forms collapse at eta = 0: the stabiliser of the null square in the conformal group
# (GATE_6_PROOF, "The Baikov frame", Proposition S).

def _stabiliser_frame(T, dps):
    """Embedding X(x) = (x, x^2, 1) with <X, Y> = x.y - (a d + b c)/2 (so <X(x), X(y)> = -(x - y)^2/2), the square of
    `twisted_cycle._square_vectors` (x2 = 0, s = -1, t = -T), and isotropic vectors e+, e- of the plane orthogonal to the
    span V of the four X(x_i): N = (e2, 0, 0) and the solution M with no e2 component."""
    T = mp.mpmathify(T)
    G = [1, -1, -1, -1]
    md = lambda u, v: sum(G[i] * u[i] * v[i] for i in range(4))
    p1 = [mp.mpf(1) / 2, 0, 0, mp.mpf(1) / 2]
    p2 = [-mp.mpf(1) / 2, 0, 0, mp.mpf(1) / 2]
    e1 = [0, 1, 0, 0]
    c = mp.sqrt(T * (T + 1))
    xs = [[-v for v in p1], [mp.mpf(0)] * 4, p2, [T * p1[i] - T * p2[i] + c * e1[i] for i in range(4)]]
    # M = (m0, m1, 0, m3; a, b): <X(x_i), M> = md(x_i, m) - (x_i^2 b + a)/2 = 0, normalised by m1 = 1
    A = mp.matrix(5, 5)
    rhs = mp.matrix(5, 1)
    for r, x in enumerate(xs):
        A[r, 0], A[r, 1], A[r, 2] = x[0], -x[1], -x[3]
        A[r, 3], A[r, 4] = -mp.mpf(1) / 2, -md(x, x) / 2
    A[4, 1], rhs[4] = 1, 1
    m0, m1, m3, a, b = mp.lu_solve(A, rhs)
    M = [m0, m1, 0, m3, a, b]
    gM = md(M[:4], M[:4]) - M[4] * M[5]
    N = [0, 0, 1, 0, 0, 0]
    lam = 1 / mp.sqrt(gM)
    ep = [N[i] + lam * M[i] for i in range(6)]
    em = [N[i] - lam * M[i] for i in range(6)]
    return xs, md, G, ep, em, T


def stabiliser_checks(T="1/3", points: int = 40, dps: int = 50, seed: int = 10) -> dict:
    """The weight form of the null square at D = 4 is exact away from z = -1.

    With u1 = x03^2/x01^2, u2 = x04^2/x02^2, u3 = w+/w- (w+- = <X(x0), e+->, the components of X(x0) orthogonal to the
    four X(x_i)) and z = x02^2 x04^2 x13^2/(x01^2 x03^2 x24^2), returns
      P_first, P_spread   P = x01^2 x02^2 x03^2 x04^2 det[d log(z, u1, u2, u3)/d x0] at random complex x0: a constant, so
                          d^4x0/prod x0i^2 = P^-1 dlog z ^ dlog u1 ^ dlog u2 ^ dlog u3;
      z_on_wpm            max |z + 1| on {w+ = 0} and {w- = 0} (both lie in z = -1);
      quad_cut_points_null, light_cones
                          the two points x*+- = (0, 1/(2 mu), -+ i/(2 mu), 0), mu^2 = (T+1)/T, are null-separated
                          from the four corners, and w+- is a constant times (x0 - x*)^2 for one of them: D+- are
                          their light cones, and u3 is a constant times (x0 - x*+)^2/(x0 - x*-)^2 (internal review)."""
    import random

    with mp.workdps(dps):
        xs, md, G, ep, em, Tm = _stabiliser_frame(mp.mpf(sp.Rational(T).p) / sp.Rational(T).q, dps)
        st = 1 / Tm                                       # x13^2 / x24^2 = s/t = (-1)/(-T)

        def w_of(x, e):
            return md(x, e[:4]) - (md(x, x) * e[5] + e[4]) / 2

        def invariants(x):
            Xs = [md([x[m] - xi[m] for m in range(4)], [x[m] - xi[m] for m in range(4)]) for xi in xs]
            return Xs, Xs[1] * Xs[3] * st / (Xs[0] * Xs[2])

        def P(x):
            Xs, _ = invariants(x)
            gX = [[2 * G[m] * (x[m] - xi[m]) / Xi for m in range(4)] for xi, Xi in zip(xs, Xs)]
            rows = [[gX[1][m] + gX[3][m] - gX[0][m] - gX[2][m] for m in range(4)],
                    [gX[2][m] - gX[0][m] for m in range(4)],
                    [gX[3][m] - gX[1][m] for m in range(4)]]
            wp, wm = w_of(x, ep), w_of(x, em)
            gp = [G[m] * ep[m] - G[m] * x[m] * ep[5] for m in range(4)]
            gm = [G[m] * em[m] - G[m] * x[m] * em[5] for m in range(4)]
            rows.append([gp[m] / wp - gm[m] / wm for m in range(4)])
            return Xs[0] * Xs[1] * Xs[2] * Xs[3] * mp.det(mp.matrix(rows))

        rng = random.Random(seed)
        vals = [P([mp.mpc(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(4)]) for _ in range(points)]
        worst = mp.mpf(0)
        for e in (ep, em):
            for _ in range(max(points // 2, 1)):
                x = [mp.mpc(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(3)]
                f = lambda s: w_of(x + [s], e)
                C0 = f(0)
                A2, B1 = (f(1) + f(-1)) / 2 - C0, (f(1) - f(-1)) / 2
                r = mp.polyroots([A2, B1, C0], extraprec=2 * dps)[0] if abs(A2) > mp.mpf(10) ** (-dps // 2) else -C0 / B1
                worst = max(worst, abs(invariants(x + [r])[1] + 1))
        # D+- are the light cones of the two points null-separated from the four corners (quadruple-cut points):
        # x*+- = (0, 1/(2 mu), -+ i/(2 mu), 0), mu^2 = (T + 1)/T, and w+- is a constant times (x0 - x*+-)^2.
        mu = mp.sqrt((Tm + 1) / Tm)
        stars = [[0, 1 / (2 * mu), -1j / (2 * mu), 0], [0, 1 / (2 * mu), 1j / (2 * mu), 0]]
        null_dev = max(abs(md([st[m] - xi[m] for m in range(4)], [st[m] - xi[m] for m in range(4)]))
                       for st in stars for xi in xs)
        cone_dev = mp.mpf(0)
        for e in (ep, em):
            ratios = []
            for _ in range(6):
                x = [mp.mpc(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(4)]
                ratios.append([w_of(x, e) / md([x[m] - st[m] for m in range(4)], [x[m] - st[m] for m in range(4)])
                               for st in stars])
            # one of the two stars gives a constant ratio for each of e+, e-
            cone_dev = max(cone_dev, min(max(abs(r[i] / ratios[0][i] - 1) for r in ratios) for i in range(2)))
        return {"P_first": complex(vals[0]), "P_spread": float(max(abs(v / vals[0] - 1) for v in vals)),
                "z_on_wpm": float(worst), "quad_cut_points_null": float(null_dev), "light_cones": float(cone_dev)}


def stabiliser_generators(T="1/3") -> dict:
    """The conformal Killing fields of four-dimensional Minkowski space that vanish at the four corners (exact, sympy;
    T must make sqrt(T(T+1)) rational, e.g. 1/3). Returns their number, whether they commute, whether they preserve
    z and d^4x0/prod x0i^2, and the matrix of V_a(log u_b) for u1, u2, u3, whether it is constant, and its determinant
    (nonzero; its value depends on the basis of the algebra: -2i in this one at T = 1/3)."""
    T = sp.Rational(T)
    c = sp.sqrt(T * (T + 1))
    if not c.is_rational:
        raise ValueError("choose T with sqrt(T(T+1)) rational")
    t = sp.symbols("t0:4")
    x0 = sp.Matrix(t)
    E = [sp.Matrix([1 if i == j else 0 for i in range(4)]) for j in range(4)]
    p1, p2 = (E[0] + E[3]) / 2, -(E[0] - E[3]) / 2
    xs = [-p1, 0 * E[0], p2, T * p1 - T * p2 + c * E[1]]
    eta = sp.diag(1, -1, -1, -1)
    md = lambda a, b: a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
    a = sp.symbols("a0:4")
    b = sp.symbols("b0:4")
    lm = sp.Symbol("l")
    om = sp.symbols("o0:6")
    W = sp.zeros(4, 4)
    k = 0
    for i in range(4):
        for j in range(i + 1, 4):
            W[i, j], W[j, i] = om[k], -om[k]
            k += 1
    Wup = eta.inv() * W

    def field(xv):
        xv = sp.Matrix(xv)
        return sp.Matrix(a) + Wup * xv + lm * xv + 2 * md(sp.Matrix(b), xv) * xv - md(xv, xv) * sp.Matrix(b)

    params = list(a) + list(om) + [lm] + list(b)
    eqs = [comp for xi in xs for comp in field(xi)]
    ns = sp.Matrix([[sp.diff(e, q) for q in params] for e in eqs]).nullspace()
    gens = [sp.expand(field(x0).subs(dict(zip(params, v)))) for v in ns]
    X = [sp.expand(md(x0 - xi, x0 - xi)) for xi in xs]
    lie = lambda V, f: sp.cancel(sum(V[i] * sp.diff(f, t[i]) for i in range(4)))
    commute = all(sp.expand(sum(gens[i][j] * sp.diff(gens[k2][m], t[j]) - gens[k2][j] * sp.diff(gens[i][m], t[j])
                                for j in range(4))) == 0
                  for i in range(len(gens)) for k2 in range(i + 1, len(gens)) for m in range(4))
    logz = sp.log(X[1]) + sp.log(X[3]) - sp.log(X[0]) - sp.log(X[2])
    logw = -sum(sp.log(Xi) for Xi in X)
    # u3 = w+/w-: the isotropic vectors of the plane orthogonal to the four X(x_i), X(x) = (x, x^2, 1)
    emb = lambda x: [x[0], x[1], x[2], x[3], md(x, x), 1]
    br = lambda P_, Q_: md(P_[:4], Q_[:4]) - (P_[4] * Q_[5] + P_[5] * Q_[4]) / 2
    rows = [[xi[0], -xi[1], -xi[2], -xi[3], -sp.Rational(1, 2), -md(xi, xi) / 2] for xi in xs]
    N1, N2 = [list(v) for v in sp.Matrix(rows).nullspace()]
    lam = sp.Symbol("lam")
    r1, r2 = sp.solve(br(N1, N1) + 2 * lam * br(N1, N2) + lam ** 2 * br(N2, N2), lam)
    wp = sp.expand(br(emb(x0), [N1[i] + r1 * N2[i] for i in range(6)]))
    wm = sp.expand(br(emb(x0), [N1[i] + r2 * N2[i] for i in range(6)]))
    chars = sp.Matrix([[lie(V, sp.log(X[2]) - sp.log(X[0])), lie(V, sp.log(X[3]) - sp.log(X[1])),
                        lie(V, sp.log(wp) - sp.log(wm))] for V in gens])
    return {"count": len(gens), "commute": commute,
            "preserve_z": all(lie(V, logz) == 0 for V in gens),
            "preserve_w": all(sp.cancel(sum(sp.diff(V[i], t[i]) for i in range(4)) + lie(V, logw)) == 0 for V in gens),
            "characters": chars, "characters_constant": all(sp.diff(ch, v) == 0 for ch in chars for v in t),
            "characters_det": sp.simplify(chars.det())}


# ---------------------------------------------------------------------------------------------------------------
# The first order in eta (GATE_6_PROOF, "The Baikov frame", Proposition S'): u_q = eta v_q with v_q explicit.

def _laurent(expr, z):
    """{exponent tuple: Fraction} of a Laurent polynomial in z (denominator a monomial)."""
    from fractions import Fraction
    num, den = sp.fraction(sp.together(sp.expand(expr)))
    dpoly = sp.Poly(sp.factor(den), *z)
    if len(dpoly.terms()) != 1:
        raise ValueError("denominator is not a monomial")
    (dexp, dcoef), = dpoly.terms()
    out = {}
    for e, cf in sp.Poly(sp.expand(num), *z).terms():
        k = tuple(a - b for a, b in zip(e, dexp))
        r = sp.Rational(cf) / dcoef
        out[k] = out.get(k, Fraction(0)) + Fraction(int(r.p), int(r.q))
    return {k: v for k, v in out.items() if v}


def first_order_forms(p="1/7", s="-1", t="-1/3", eta=None) -> dict:
    """The forms of Proposition S', as {exponent n: coefficient} for z^p z^n w (window normalisation, level 0).

    z = (s/t) z2 z4/(z1 z3), c_k = M[z^(p+k)]/M[z^(p+1)] = (-1)^(k-1) (p+1)/(p+k), u_k = z^(p+k) w - c_k z^(p+1) w,
    K = (s/t)[z2 z4 (z1 + z3)/(z1 z3) - (z2 + z4)] = -(1+z) Z(log G) at s = -1 (the window's s; for general s the
    identity holds for (z2 + z4)/t - z (z1 + z3)/s, which is this divided by -s), v_k = K phi_k w with phi_k = f_k/(1+z),
    f_k = z^(p+k)/(p+k) - c_k z^(p+1)/(p+1); gt = z^(p-1)((1+p) z - (1-p)). Returns u_k, v_k (k = -1, 0), "KzG" =
    (K + z) gt w, "omega1" = z^(p+1) w, and, if eta is given, "u_k - eta v_k"."""
    P, S_, T_ = sp.Rational(p), sp.Rational(s), sp.Rational(t)
    z = sp.symbols("z1:5")
    st = S_ / T_
    Zc = st * z[1] * z[3] / (z[0] * z[2])
    c = lambda k: (-1) ** (k - 1) * (P + 1) / (P + k)
    K = st * (z[1] * z[3] * (z[0] + z[2]) / (z[0] * z[2]) - (z[1] + z[3]))
    phi = {-1: (1 - Zc) / (Zc * (P - 1)), 0: 1 / P}
    out = {"omega1": _laurent(Zc, z), "KzG": _laurent((K + Zc) * ((1 + P) - (1 - P) / Zc), z)}
    for k in (-1, 0):
        out[f"u{k}"] = _laurent(Zc ** k - c(k) * Zc, z)
        out[f"v{k}"] = _laurent(K * phi[k], z)
        if eta is not None:
            out[f"u{k} - eta v{k}"] = _laurent(Zc ** k - c(k) * Zc - sp.Rational(eta) * K * phi[k], z)
    return out


def frame_log_G(T="1/3") -> dict:
    """The vector field Z dual to dlog z in the frame (dlog z, dlog u1, dlog u2, dlog u3), in Baikov variables: Z(log z) =
    1, Z(log z3/z1) = Z(log z4/z2) = 0, Z(log G/m^2) = 0 with m = <X(x0), M> (linear in z). Returns m, and (1 + z) Z(log G)
    + K, which vanishes identically (exact). T must make sqrt(T(T+1)) rational, or be "mu": then T = 1/(mu^2 - 1),
    sqrt(T(T+1)) = mu/(mu^2 - 1) with mu a symbol, and the identity is checked for every T at once."""
    if T == "mu":
        mu = sp.Symbol("mu", positive=True)
        T, c = 1 / (mu ** 2 - 1), mu / (mu ** 2 - 1)
    else:
        T = sp.Rational(T)
        c = sp.sqrt(T * (T + 1))
        if not c.is_rational:
            raise ValueError("choose T with sqrt(T(T+1)) rational, or T = 'mu'")
    s_, t_ = sp.Integer(-1), -T
    al, be, ka, si = sp.symbols("alpha beta kappa sigma")
    z = sp.symbols("z1:5")
    E = [sp.Matrix([1 if i == j else 0 for i in range(4)]) for j in range(4)]
    p1, p2 = (E[0] + E[3]) / 2, -(E[0] - E[3]) / 2
    xs = [-p1, 0 * E[0], p2, T * p1 - T * p2 + c * E[1]]
    md = lambda a, b: a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
    xpar = al * p1 + be * p2 + ka * E[1]
    zz = [sp.expand(md(xpar - xi, xpar - xi) - si) for xi in xs]
    sol = sp.solve([zz[i] - z[i] for i in range(4)], [al, be, ka, si], dict=True)[0]
    emb = lambda x, x2: [x[0], x[1], x[2], x[3], x2, 1]
    br = lambda X, Y: md(X[:4], Y[:4]) - (X[4] * Y[5] + X[5] * Y[4]) / 2
    m0, m1, m3, a, b = sp.symbols("m0 m1 m3 a b")
    Mv = [m0, m1, 0, m3, a, b]
    msol = sp.solve([br(emb(xi, md(xi, xi)), Mv) for xi in xs] + [m1 - 1], [m0, m1, m3, a, b], dict=True)[0]
    Mv = [sp.sympify(v).subs(msol) for v in Mv]
    m = sp.expand(br(emb(xpar, md(xpar, xpar) - si), Mv).subs(sol))
    G, zs = baikov_gram(s_, t_)
    G = sp.expand(G.subs(dict(zip(zs, z))))
    Eu = lambda f, idx: sp.expand(sum(z[i] * sp.diff(f, z[i]) for i in idx))
    A = -(m * Eu(G, (1, 3)) - 2 * G * Eu(m, (1, 3))) / (2 * (m * Eu(G, (0, 1, 2, 3)) - 2 * G * Eu(m, (0, 1, 2, 3))))
    ZlogG = (A * Eu(G, (0, 1, 2, 3)) + Eu(G, (1, 3)) / 2) / G
    st = s_ / t_
    Zc = st * z[1] * z[3] / (z[0] * z[2])
    K = st * (z[1] * z[3] * (z[0] + z[2]) / (z[0] * z[2]) - (z[1] + z[3]))
    return {"m": sp.factor(m), "identity": sp.simplify(sp.cancel((1 + Zc) * ZlogG + K))}


# ---------------------------------------------------------------------------------------------------------------
# The pole bound on the window forms (GATE_6_PROOF, "The Baikov frame", part 6).

def window_pole_order(n, m) -> int:
    """Upper bound on the order of the pole at eta = 0 of the period of the window form J(n, m) = int z^n G^(gamma+m)
    prod z_i^beta_i d^4z (beta = -(1+p, 1-p, 1+p, 1-p), p not an integer), from the pinches of its Mellin-Barnes form.
    Its box has indices nu0 + d with d = -n, i.e. (1+p+d1, 1-p+d2, 1+p+d3, 1-p+d4), in D = 4 + 2 eta + 2m (an internal
    review corrected the sign: an earlier version attached nu0 + n).

    With D_ = sum d: left p-type poles Gamma(nu2 + w), Gamma(nu4 + w) at w = p - 1 - j, j >= d2 (resp. d4); right p-type
    poles Gamma(nu1 - lambda - w), Gamma(nu3 - lambda - w) at w = p - 1 + J + eta, J >= d1 - D_ + m (resp. d3 - D_ + m).
    A left pole of order a meeting a right pole of order b gives eta^-(a+b-1). The integer-type poles (Gamma(lambda + w)
    against Gamma(-w)) pinch, simply, iff 2 + D_ - m <= 0. The prefactor 1/Gamma(2 eta + 2m - D_) has a simple zero iff
    2m <= D_. A double-double pinch forces 2m <= D_, so the bound is at most 2."""
    d = [-x for x in n]
    N = sum(d)
    lo = min(-d[1], -d[3], d[0] - N + m, d[2] - N + m) - 1
    hi = max(-d[1], -d[3], d[0] - N + m, d[2] - N + m) + 1
    best = 0
    for J in range(lo, hi + 1):
        a = sum(1 for i in (1, 3) if J <= -d[i])
        b = sum(1 for i in (0, 2) if J >= d[i] - N + m)
        if a and b:
            best = max(best, a + b - 1)
    if 2 + N - m <= 0:
        best = max(best, 1)
    return best - (1 if 2 * m - N <= 0 else 0)


def mb_box_general(nu, D, S="2.9", T="1.1", K: int = 60):
    """The massless box with light-like legs and general indices nu in D dimensions, from its one-fold Mellin-Barnes
    form closed to the right (residues on small circles, so that double poles and nearly pinching poles are handled;
    S, T > 0, T < S). Use at 25 digits or more. Returns pi^(D/2)/(prod Gamma(nu_i) Gamma(D - |nu|)) times the sum."""
    S, T = mp.mpf(S), mp.mpf(T)
    nu1, nu2, nu3, nu4 = [mp.mpmathify(v) for v in nu]
    D = mp.mpmathify(D)
    lam = nu1 + nu2 + nu3 + nu4 - D / 2

    def f(w):
        return (mp.gamma(-w) * mp.gamma(lam + w) * mp.gamma(nu1 - lam - w) * mp.gamma(nu3 - lam - w)
                * mp.gamma(nu2 + w) * mp.gamma(nu4 + w) * T ** w * S ** (-lam - w))

    right = [mp.mpf(k) for k in range(K)] + [nu1 - lam + k for k in range(K)] + [nu3 - lam + k for k in range(K)]
    left = [-lam - k for k in range(K + 10)] + [-nu2 - k for k in range(K + 10)] + [-nu4 - k for k in range(K + 10)]
    tiny = mp.mpf(10) ** (-(mp.mp.dps - 10))
    clusters = []
    for w0 in right:
        if not any(abs(w0 - c) < tiny for c in clusters):
            clusters.append(w0)
    total = mp.mpf(0)
    for w0 in clusters:
        r = min(abs(w0 - x) for x in right + left if abs(w0 - x) > tiny) / 4
        total -= mp.quad(lambda th: f(w0 + r * mp.expj(th)) * r * mp.expj(th),
                         [0, mp.pi / 2, mp.pi, 3 * mp.pi / 2, 2 * mp.pi]) / (2 * mp.pi)
    pref = mp.pi ** (D / 2) * mp.rgamma(D - (nu1 + nu2 + nu3 + nu4))
    for x in (nu1, nu2, nu3, nu4):
        pref /= mp.gamma(x)
    return pref * total


# ---------------------------------------------------------------------------------------------------------------
# The torsion at eta = 0 (GATE_6_PROOF, "The Baikov frame", part 7, Proposition J).

def torsion_forms(p="1/7", s="-1", t="-17/10") -> dict:
    """tau_a = sigma_a z^(p+1) w with sigma_1 = (z1 - z3)/s, sigma_2 = (z2 - z4)/t, the conformal factors of the two
    scaling generators of the stabiliser (normalised with characters (2,0,0) and (0,2,0) on (u1, u2, u3)), as
    {exponent n: coefficient} for z^p z^n w (window normalisation). Each is exact for every eta != 0:
    nabla_eta iota_V(z^(p+1) w) = 2 eta sigma_V z^(p+1) w."""
    S_, T_ = sp.Rational(s), sp.Rational(t)
    z = sp.symbols("z1:5")
    Zc = (S_ / T_) * z[1] * z[3] / (z[0] * z[2])
    return {"tau1": _laurent((z[0] - z[2]) / S_ * Zc, z), "tau2": _laurent((z[1] - z[3]) / T_ * Zc, z)}


def _stabiliser_fields(T):
    """The conformal Killing fields vanishing at the four corners (sympy, exact; T with sqrt(T(T+1)) rational)."""
    T = sp.Rational(T)
    c = sp.sqrt(T * (T + 1))
    t = sp.symbols("t0:4")
    x0 = sp.Matrix(t)
    E = [sp.Matrix([1 if i == j else 0 for i in range(4)]) for j in range(4)]
    p1, p2 = (E[0] + E[3]) / 2, -(E[0] - E[3]) / 2
    xs = [-p1, 0 * E[0], p2, T * p1 - T * p2 + c * E[1]]
    eta = sp.diag(1, -1, -1, -1)
    md = lambda a, b: a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
    a = sp.symbols("a0:4"); b = sp.symbols("b0:4"); lm = sp.Symbol("l"); om = sp.symbols("o0:6")
    W = sp.zeros(4, 4)
    k = 0
    for i in range(4):
        for j in range(i + 1, 4):
            W[i, j], W[j, i] = om[k], -om[k]
            k += 1
    Wup = eta.inv() * W

    def field(xv):
        xv = sp.Matrix(xv)
        return sp.Matrix(a) + Wup * xv + lm * xv + 2 * md(sp.Matrix(b), xv) * xv - md(xv, xv) * sp.Matrix(b)

    params = list(a) + list(om) + [lm] + list(b)
    ns = sp.Matrix([[sp.diff(e, q) for q in params] for xi in xs for e in field(xi)]).nullspace()
    return [sp.expand(field(x0).subs(dict(zip(params, v)))) for v in ns], t


def h3_cycle_periods(cycle: int = 2, p=1 / 7, T="1/3", u1=None, u2=None, n_phi: int = 48, n_psi: int = 12) -> dict:
    """Periods of the closed 3-forms xi_V = iota_V(z^(p+1) w), at eta = 0, over the 3-cycle C_cycle = S^2 x S^1.

    In the embedding, X = c1 X1 + c3 X3 + c2 X2 + c4 X4 + alpha e+ + beta e- with c1 c3 = 1, c1/c3 = u1, c2 c4 = (s/t) z,
    c2/c4 = u2, alpha beta = s(1+z)/(2<e+,e->), beta/alpha = u3 = 1, and x0 = X[0:4]/X[5]. The S^2 is z = e^(i phi),
    phi in [-pi, pi], times the circle (alpha, beta) -> (alpha e^(-i psi3), beta e^(i psi3)), which collapses at
    phi = +-pi (alpha = beta = 0). The S^1 is (c2, c4) -> (c2 e^(i psi), c4 e^(-i psi)) for cycle 2, (c1, c3) for cycle 1.
    Gauss-Legendre in phi, trapezoid in the circles, numpy (finite differences of step 1e-6). Returns, for each
    generator (identified by its characters on u1, u2), the period and the prediction from Proposition S's frame:
    (4 i chi/P)(2 pi)^2 * 2 sin(pi(p+1))/(p+1) in absolute value, P = 16 i T, with chi the generator's character on u1
    for cycle 2 and on u2 for cycle 1 (iota_V w = -(chi/P) dlog z ^ dlog u2 ^ dlog u3 for V acting on u1, so it pairs
    with the u2-circle); the prediction is zero for the others.

    The cycle must avoid infinity (X[5] = 0). The defaults (u1, u2) = (100, 2) for cycle 2 and (9, 100) for cycle 1
    make the fixed pair dominate: "X5_lower_bound" is |c1 + c3| - max|c2 + c4| - max|alpha e+[5] + beta e-[5]| (cycle 2;
    the roles exchanged for cycle 1), positive, and "X5_min" the smallest |X[5]| on the nodes. (An earlier version used
    u1 = 9, u2 = 2 for both; an internal review found that the cycle then passes through infinity, which a grid check
    had missed.)"""
    import numpy as np

    if u1 is None:
        u1 = 100.0 if cycle == 2 else 9.0
    if u2 is None:
        u2 = 2.0 if cycle == 2 else 100.0

    Tf = float(sp.Rational(T))
    gens, tsym = _stabiliser_fields(T)
    fns = [sp.lambdify(tsym, list(V), "numpy") for V in gens]
    with mp.workdps(30):
        xs, md_, G, ep, em, _ = _stabiliser_frame(mp.mpf(sp.Rational(T).p) / sp.Rational(T).q, 30)
        xs = np.array([[complex(v) for v in x] for x in xs])
        ep = np.array([complex(v) for v in ep])
        em = np.array([complex(v) for v in em])
    s_, t_ = -1.0, -Tf
    Gm = np.array([1.0, -1.0, -1.0, -1.0])
    md = lambda a, b: np.sum(Gm * a * b, axis=-1)
    emb = lambda x: np.array([x[0], x[1], x[2], x[3], md(x, x), 1.0])
    br = lambda X, Y: md(X[:4], Y[:4]) - (X[4] * Y[5] + X[5] * Y[4]) / 2
    Xc = [emb(x) for x in xs]
    kap = br(ep, em)

    def points(phi, psi, psi3):
        z = np.exp(1j * phi)
        sz = np.exp(0.5j * phi)
        opz = 1 + z
        amp = np.sqrt(np.abs(opz)) * np.exp(0.5j * np.angle(opz))
        rot = np.exp(1j * psi)
        c1, c3 = np.sqrt(u1) * (rot if cycle == 1 else 1), (1 / rot if cycle == 1 else 1) / np.sqrt(u1)
        c2 = np.sqrt(s_ / t_ * u2) * sz * (rot if cycle == 2 else 1)
        c4 = np.sqrt(s_ / t_ / u2) * sz * (1 / rot if cycle == 2 else 1)
        al = amp * np.sqrt(s_ / (2 * kap)) * np.exp(-1j * psi3)
        be = amp * np.sqrt(s_ / (2 * kap)) * np.exp(1j * psi3)
        X = (np.multiply.outer(c1, Xc[0]) + np.multiply.outer(c3, Xc[2]) + np.multiply.outer(c2, Xc[1])
             + np.multiply.outer(c4, Xc[3]) + np.multiply.outer(al, ep) + np.multiply.outer(be, em))
        return X[..., :4] / X[..., 5:6]

    xg, wg = np.polynomial.legendre.leggauss(n_phi)
    phis, wphi = np.pi * xg, np.pi * wg
    psis = 2 * np.pi * np.arange(n_psi) / n_psi
    PHI, PSI, PSI3 = np.meshgrid(phis, psis, psis, indexing="ij")
    h = 1e-6
    x = points(PHI, PSI, PSI3)
    a_max = np.sqrt(2.0) * abs(np.sqrt(s_ / (2 * kap)))
    tail = a_max * (abs(ep[5]) + abs(em[5]))
    pair_fixed = (np.sqrt(u1) + 1 / np.sqrt(u1)) if cycle == 2 else np.sqrt(abs(s_ / t_)) * (np.sqrt(u2) + 1 / np.sqrt(u2))
    pair_rot = np.sqrt(abs(s_ / t_)) * (np.sqrt(u2) + 1 / np.sqrt(u2)) if cycle == 2 else (np.sqrt(u1) + 1 / np.sqrt(u1))
    X5_bound = float(pair_fixed - pair_rot - tail)
    def x5(phi, psi, psi3):
        z = np.exp(1j * phi); sz = np.exp(0.5j * phi); opz = 1 + z
        amp = np.sqrt(np.abs(opz)) * np.exp(0.5j * np.angle(opz)); rot = np.exp(1j * psi)
        c1, c3 = np.sqrt(u1) * (rot if cycle == 1 else 1), (1 / rot if cycle == 1 else 1) / np.sqrt(u1)
        c2 = np.sqrt(s_ / t_ * u2) * sz * (rot if cycle == 2 else 1)
        c4 = np.sqrt(s_ / t_ / u2) * sz * (1 / rot if cycle == 2 else 1)
        al = amp * np.sqrt(s_ / (2 * kap)) * np.exp(-1j * psi3); be = amp * np.sqrt(s_ / (2 * kap)) * np.exp(1j * psi3)
        return c1 + c3 + c2 + c4 + al * ep[5] + be * em[5]
    fine = np.linspace(-np.pi, np.pi, 121)
    F1_, F2_, F3_ = np.meshgrid(fine, np.linspace(0, 2 * np.pi, 121), np.linspace(0, 2 * np.pi, 121), indexing="ij")
    X5_min = float(np.min(np.abs(x5(F1_, F2_, F3_))))
    d = [(points(PHI + h, PSI, PSI3) - points(PHI - h, PSI, PSI3)) / (2 * h),
         (points(PHI, PSI + h, PSI3) - points(PHI, PSI - h, PSI3)) / (2 * h),
         (points(PHI, PSI, PSI3 + h) - points(PHI, PSI, PSI3 - h)) / (2 * h)]
    X2 = np.stack([md(x - xi, x - xi) for xi in xs], axis=-1)
    den = np.prod(X2, axis=-1)
    grad = lambda i: 2 * Gm * (x - xs[i]) / X2[..., i:i + 1]
    out = {}
    for gi, f in enumerate(fns):
        V = np.stack(np.broadcast_arrays(*[np.asarray(c, dtype=complex) for c in f(*np.moveaxis(x, -1, 0))]), axis=-1)
        ch1 = complex(np.mean(np.sum(V * (grad(2) - grad(0)), axis=-1)))
        ch2 = complex(np.mean(np.sum(V * (grad(3) - grad(1)), axis=-1)))
        M = np.stack([V, d[0], d[1], d[2]], axis=-2)
        dens = np.linalg.det(M) / den
        inner = dens.sum(axis=(1, 2)) * (2 * np.pi / n_psi) ** 2
        period = complex(np.sum(wphi * np.exp(1j * (p + 1) * phis) * inner))
        chi = ch1 if cycle == 2 else ch2          # iota_V w contains dlog u2 (cycle 2) when V acts on u1, and vice versa
        pred = abs(4 * chi / (16 * Tf)) * (2 * np.pi) ** 2 * abs(2 * np.sin(np.pi * (p + 1)) / (p + 1))
        out[gi] = {"characters": (round(ch1.real, 8), round(ch2.real, 8)), "period": period, "predicted_abs": pred}
    out["X5_lower_bound"], out["X5_min"] = X5_bound, X5_min
    return out


# ---------------------------------------------------------------------------------------------------------------
# The class identity in the directions the power forms do not see (GATE_6_PROOF, "The Baikov frame", part 8).

def hidden_direction_check(p=0.3, angle: float = 1.1, region: str = "--", n: int = 8, nxi: int = 16, dps: int = 30) -> dict:
    """Compare, for q = p - 1 and q = p, the Mellin-Barnes ratio R_Sigma(q) = (b_q - c_q b_(p+1))/a_(p+1) with the
    corner-tube ratio R_T(q) = A(v_q)/A(z^(p+1) w), A(F) = N(F) + (F1(F) + F2(F))/2 over one edge piece (near-end torus at
    x2, far corner tori at x3).

    a_q, b_q are the eta^-2, eta^-1 coefficients of the period of z^q w (the box, by the box identity), fitted from
    eta = 4e-3 .. 2.5e-4; c_q = M[z^q]/M[z^(p+1)]; v_q = K phi_q w is the holomorphic extension of u_q/eta (Proposition
    S'), with K = -(1/t)[z2 z4 (z1 + z3)/(z1 z3) - (z2 + z4)] for general s, phi_(p-1) = z^(p-1)(1 - z)/(p - 1),
    phi_p = z^p/p. If condition 2 holds as a class identity, R_Sigma = R_T. Also returns the consistency ratios
    A(z^q)/A(z^(p+1)) and a_q/a_(p+1), both equal to c_q."""
    import numpy as np

    from . import lorentzian_cusp as lc
    from . import lorentzian_edges as le
    from . import twisted_cycle as tc

    Z, X = lc.real_square_twistors(region, angle)
    s = complex(le.msq(X[2] - X[0])).real
    t = complex(le.msq(X[3] - X[1])).real
    K = lambda I: -(1 / t) * (I[1] * I[3] * (I[0] + I[2]) / (I[0] * I[2]) - (I[1] + I[3]))
    W = {"z^(p+1)": lambda L, I: np.exp((p + 1) * L), "z^(p-1)": lambda L, I: np.exp((p - 1) * L),
         "z^p": lambda L, I: np.exp(p * L),
         "v_(p-1)": lambda L, I: K(I) * np.exp((p - 1) * L) * (1 - np.exp(L)) / (p - 1),
         "v_p": lambda L, I: K(I) * np.exp(p * L) / p}
    N = tc.near_end_lifted_periods(ps=(), n=n, nxi=nxi, region=region, angle=angle, general=W)["general"]
    F1 = tc.far_end_lifted_periods(1, ps=(), n=n, nxi=nxi, region=region, angle=angle, general=W)["general"]
    F2 = tc.far_end_lifted_periods(2, ps=(), n=n, nxi=nxi, region=region, angle=angle, general=W)["general"]
    A = {k: N[k] + (F1[k] + F2[k]) / 2 for k in W}
    M = lambda q: np.sin(np.pi * q) / (np.pi * q)
    c = {-1: M(p - 1) / M(p + 1), 0: M(p) / M(p + 1)}
    with mp.workdps(dps):
        etas = [mp.mpf(e) for e in ("4e-3", "2e-3", "1e-3", "5e-4", "2.5e-4")]
        V = mp.matrix([[e ** k for k in range(len(etas))] for e in etas])
        ab = {}
        for k in (-1, 0, 1):
            vals = [e ** 2 * box_power_period(mp.mpmathify(p) + k, e, mp.mpf(-s), mp.mpf(-t)) for e in etas]
            co = mp.lu_solve(V, mp.matrix(vals))
            ab[k] = (complex(co[0]), complex(co[1]))
    out = {"s": s, "t": t, "ends": {"N": N, "F1": F1, "F2": F2}}
    for k, name, zname in ((-1, "v_(p-1)", "z^(p-1)"), (0, "v_p", "z^p")):
        RS = (ab[k][1] - c[k] * ab[1][1]) / ab[1][0]
        RT = A[name] / A["z^(p+1)"]
        out[f"q=p{k:+d}"] = {"R_Sigma": RS, "R_T": RT, "relative_difference": abs(RT - RS) / abs(RS),
                             "tube_consistency": A[zname] / A["z^(p+1)"] / c[k] - 1,
                             "MB_consistency": ab[k][0] / ab[1][0] / c[k] - 1}
    return out


def corner_torus_period_matrix(p=0.3, angle: float = 1.1, region: str = "--", n: int = 8, nxi: int = 16) -> dict:
    """The corner tori as cycles at eta = 0 (GATE_6_PROOF, "The Baikov frame", part 9).

    Rows: the tori N (near end, x2), F1, F2 (far corners, x3) of the first edge piece, and gN, gF1, gF2 of the second,
    g the proper orthochronous isometry x_i -> x_(i+2) (their periods are those of N, F with the weight pulled back,
    I_j -> I_(j+2); z, K and w are invariant). Each is a compact chain closed on the cover where log z is single-valued,
    so a twisted cycle at eta = 0. Columns: z^(p+1) w, v_(p-1), v_p, tau_1, tau_2, each row divided by its z^(p+1) w
    period. Returns the matrix, sigma = (tau_1, tau_2)/z^(p+1) w per torus (sigma_a at the corner: (0, -1) at x2,
    (1, 0) at x3, (0, 1) at x4, (-1, 0) at x1), the singular values divided by the largest, and the null vector scaled
    to compare with ((1 + p), p (1 - p)^2, 2 p^3, 0, 0), the first-order relation (Y exact at eta = 0)."""
    import numpy as np

    from . import lorentzian_cusp as lc
    from . import lorentzian_edges as le
    from . import twisted_cycle as tc

    Z, X = lc.real_square_twistors(region, angle)
    s = complex(le.msq(X[2] - X[0])).real
    t = complex(le.msq(X[3] - X[1])).real
    K = lambda I: -(1 / t) * (I[1] * I[3] * (I[0] + I[2]) / (I[0] * I[2]) - (I[1] + I[3]))
    cols = ("z^(p+1)", "v_(p-1)", "v_p", "tau_1", "tau_2")

    def forms(P):
        return {"z^(p+1)": lambda L, I: np.exp((p + 1) * L),
                "v_(p-1)": lambda L, I: K(P(I)) * np.exp((p - 1) * L) * (1 - np.exp(L)) / (p - 1),
                "v_p": lambda L, I: K(P(I)) * np.exp(p * L) / p,
                "tau_1": lambda L, I: (P(I)[0] - P(I)[2]) / s * np.exp((p + 1) * L),
                "tau_2": lambda L, I: (P(I)[1] - P(I)[3]) / t * np.exp((p + 1) * L)}

    W = {("", k): f for k, f in forms(lambda I: I).items()}
    W.update({("g", k): f for k, f in forms(lambda I: (I[2], I[3], I[0], I[1])).items()})
    ends = {"N": tc.near_end_lifted_periods(ps=(), n=n, nxi=nxi, region=region, angle=angle, general=W)["general"]}
    for c in (1, 2):
        ends[f"F{c}"] = tc.far_end_lifted_periods(c, ps=(), n=n, nxi=nxi, region=region, angle=angle,
                                                  general=W)["general"]
    rows = {pre + name: [P[(pre, k)] / P[(pre, "z^(p+1)")] for k in cols] for pre in ("", "g") for name, P in ends.items()}
    M = np.array(list(rows.values()))
    _, sv, Vh = np.linalg.svd(M)
    null = Vh[-1].conj()
    ref = np.array([1 + p, p * (1 - p) ** 2, 2 * p ** 3, 0, 0], complex)
    null = null / null[0] * ref[0]
    return {"columns": cols, "rows": rows, "sigma": {k: (r[3], r[4]) for k, r in rows.items()},
            "singular_values": [float(x / sv[0]) for x in sv],
            "null_vector_error": float(np.max(np.abs(null - ref)) / np.max(np.abs(ref))),
            "z^(p+1)_periods": {k: P[("", "z^(p+1)")] for k, P in ends.items()}}


def window_box(n, eta, p, S, T, K: int = 60):
    """(-1)^|n| times the Euclidean box with indices nu0 - n, nu0 = (1+p, 1-p, 1+p, 1-p), in D = 4 + 2 eta (x13^2 = S,
    x24^2 = T > 0; relabelled to (nu2, nu3, nu4, nu1) with (T, S) when T > S). At level 0 it is proportional, with one
    constant for every n, to the Lorentzian period of the window form z^p z^n w (GATE_6_PROOF, part 6 step 2). The sign
    (-1)^|n|, |n| = n1 + n2 + n3 + n4, is there because the window z_i are the Lorentzian x0i^2, the negatives of the
    Euclidean squared distances (part 10, run 20)."""
    p = mp.mpmathify(p)
    nu = tuple((1 + p, 1 - p, 1 + p, 1 - p)[i] - n[i] for i in range(4))
    sign = (-1) ** sum(n)
    if T < S:
        return sign * mb_box_general(nu, 4 + 2 * eta, S, T, K=K)
    return sign * mb_box_general((nu[1], nu[2], nu[3], nu[0]), 4 + 2 * eta, T, S, K=K)


def third_direction_check(p=0.3, angle: float = 1.1, region: str = "--", n: int = 8, nxi: int = 16,
                          window=("3/10", "-17/10", 3), mb: bool = True, dps: int = 30, tubes: bool = True) -> dict:
    """The frame's third direction at the double pole (GATE_6_PROOF, "The Baikov frame", part 10).

    Window (if `window` = (p, t, N) is given; s = -1, eta = 0, large prime): the ranks of z^(p+1) w, v_(p-1), v_p, tau_1,
    tau_2 (4: the relation Y) and with Phi0 = z1 z2 z^p w added (5: Phi0 spans the remaining class), and at a random eta
    the rank of the three frame forms with Phi0 (3: no extra class). Tubes: D_T(F) = A(F) + A(g^* F) over both edge
    pieces (near torus + half the far tori; g^*: I_j -> I_(j+2)) for z^(p+1) w, z^p w and Phi0, divided by the first,
    and the largest single-torus ratio for Phi0. Mellin-Barnes (if mb): the eta^-2 and eta^-1 coefficients of
    `window_box` (with the sign (-1)^|n|), fitted from eta = 4e-3 .. 2.5e-4, for
    the same forms and for z1 z^p w (odd |n|), divided by the eta^-2 coefficient of z^(p+1) w. Prediction: both sides
    give c_0 = M[z^p]/M[z^(p+1)] for z^p w and 0 for Phi0 (the pole bound on one side, the corner values on the other),
    and Mellin-Barnes gives s c_0/4 for z1 z^p w (z1 = s at x3 only; run 20). The quoted tube values used n = 12,
    nxi = 24. `tubes` = False skips the tori; s and t of the square are returned. The tubes also give the largest
    single-torus ratio for (K+z) g~ w, g~ = z^(p-1)((1+p) z - (1-p)) (part 12: 0 on every torus, by the residue
    mechanism), and the ratios K z^p w / z^p w on the near torus and on F1 (1 and p/(p+1): K is 1 on the near fibre and
    acts as -z on the far one; here K = (z2 + z4)/t - z (z1 + z3)/s)."""
    from fractions import Fraction

    import flint
    import numpy as np

    from . import lorentzian_cusp as lc
    from . import lorentzian_edges as le
    from . import twisted_cycle as tc

    phi = (1, 1, 0, 0)
    out = {}
    if window is not None:
        P, Tw, N = window
        q = IBP_PRIMES[1]
        fo, tf = first_order_forms(p=P, s="-1", t=Tw), torsion_forms(p=P, s="-1", t=Tw)
        forms = {"w1": fo["omega1"], "v-1": fo["v-1"], "v0": fo["v0"], "tau1": tf["tau1"], "tau2": tf["tau2"],
                 "Phi0": {phi: Fraction(1)}}

        def rank(eta, names):
            res = ibp_window(N=N, eta=eta, p=P, s="-1", t=Tw, forms=forms)["form_residues"]
            cols = sorted(set().union(*[set(res[k]) for k in names]))
            M = flint.nmod_mat(len(names), max(len(cols), 1), q)
            for i, k in enumerate(names):
                for c, v in res[k].items():
                    M[i, cols.index(c)] = v
            return M.rank()

        names = ["w1", "v-1", "v0", "tau1", "tau2"]
        out["window"] = {"rank_five": rank("0", names), "rank_with_Phi0": rank("0", names + ["Phi0"]),
                         "rank_random_eta": rank("random", ["w1", "v-1", "v0", "Phi0"])}
    Z, X = lc.real_square_twistors(region, angle)
    s = complex(le.msq(X[2] - X[0])).real
    t = complex(le.msq(X[3] - X[1])).real
    out["s"], out["t"] = s, t
    F = {"w1": {(-1, 1, -1, 1): s / t}, "z^p": {(0, 0, 0, 0): 1.0}, "Phi0": {phi: 1.0}}
    zm = (-1, 1, -1, 1)
    Kg = {(0, 1, 0, 0): (1 + p) / t, (0, 0, 0, 1): (1 + p) / t, (0, 1, -1, 1): -(1 + p) / t, (-1, 1, 0, 1): -(1 + p) / t,
          zm: (1 + p) * s / t, (1, 0, 1, -1): -(1 - p) / s, (1, -1, 1, 0): -(1 - p) / s, (1, 0, 0, 0): (1 - p) / s,
          (0, 0, 1, 0): (1 - p) / s, (0, 0, 0, 0): -(1 - p)}
    gperm = lambda m: (m[2], m[3], m[0], m[1])
    W = {}
    Kp = {(0, 1, 0, 0): 1 / t, (0, 0, 0, 1): 1 / t, (0, 1, -1, 1): -1 / t, (-1, 1, 0, 1): -1 / t}
    for k, f in (dict(F, Kg=Kg, **{"Kz^p": Kp}).items() if tubes else ()):
        for pre, perm in (("", lambda m: m), ("g", gperm)):
            W[(pre, k)] = (lambda L, I, f=f, perm=perm: sum(c * np.prod([I[i] ** perm(m)[i] for i in range(4)])
                                                            for m, c in f.items()) * np.exp(p * L))
    if tubes:
        ends = {"N": tc.near_end_lifted_periods(ps=(), n=n, nxi=nxi, region=region, angle=angle, general=W)["general"]}
        for c in (1, 2):
            ends[f"F{c}"] = tc.far_end_lifted_periods(c, ps=(), n=n, nxi=nxi, region=region, angle=angle,
                                                      general=W)["general"]
        A = {key: ends["N"][key] + (ends["F1"][key] + ends["F2"][key]) / 2 for key in W}
        At = {k: A[("", k)] + A[("g", k)] for k in F}
        out["tubes"] = {"z^p": At["z^p"] / At["w1"], "Phi0": At["Phi0"] / At["w1"],
                        "Phi0_single_torus_max": max(abs(ends[k][(pre, "Phi0")] / ends[k][(pre, "w1")])
                                                     for k in ends for pre in ("", "g")),
                        "Kg_single_torus_max": max(abs(ends[k][(pre, "Kg")] / ends[k][(pre, "w1")])
                                                   for k in ends for pre in ("", "g")),
                        "K_near": ends["N"][("", "Kz^p")] / ends["N"][("", "z^p")],
                        "K_far": ends["F1"][("", "Kz^p")] / ends["F1"][("", "z^p")]}
    pm = mp.mpmathify(p)
    out["c_0"] = complex(mp.sin(mp.pi * pm) / (mp.pi * pm) / (mp.sin(mp.pi * (pm + 1)) / (mp.pi * (pm + 1))))
    if mb:
        with mp.workdps(dps):
            S, T = mp.mpf(-s), mp.mpf(-t)

            def box(m, eta):
                return window_box(m, eta, pm, S, T)

            etas = [mp.mpf(e) for e in ("4e-3", "2e-3", "1e-3", "5e-4", "2.5e-4")]
            V = mp.matrix([[e ** k for k in range(5)] for e in etas])
            co = {}
            for k, f in dict(F, z1={(1, 0, 0, 0): 1.0}).items():
                vals = [e ** 2 * sum(c * box(m, e) for m, c in f.items()) for e in etas]
                sol = mp.lu_solve(V, mp.matrix(vals))
                co[k] = (complex(sol[0]), complex(sol[1]))
            out["mellin_barnes"] = {"z^p": co["z^p"][0] / co["w1"][0], "Phi0": co["Phi0"][0] / co["w1"][0],
                                    "Phi0_simple_pole": co["Phi0"][1] / co["w1"][0], "z1": co["z1"][0] / co["w1"][0]}
    return out


def infinity_vanishing_data() -> dict:
    """The exact data behind Proposition K (GATE_6_PROOF, "The Baikov frame", part 11), for symbolic s, t.

    G_2, G_1, G_0 are the homogeneous parts of G; Gbar = G_2 + Z0 G_1 + Z0^2 G_0 is its closure in P^4. Returned: the rank
    of G_2 and whether its kernel is (1,1,1,1) (the vertex P of the cone at infinity), G_1(P), det Gbar, the determinants
    of the conics {G_2 = 0, Z_i = 0}, the discriminants of G_2 on {Z_1 = Z_3 = 0} and {Z_2 = Z_4 = 0}, for each adjacent
    pair the discriminant (zero), the double root h and dG_2/dZ_i, dG_2/dZ_(i+1) at h, the rank of Gbar restricted to
    {Z_i = Z_(i+1) = 0} (1: a perfect square, 16 Gbar = (s t Z0 - t Z3 - s Z4)^2 for i = 1) and its factored form, the
    values G_2(e_l), and the Euler characteristics of the sixteen strata Q_S = {G = 0, z_i = 0 (i in S)} with chi(U_B) = -sum (-1)^|S| chi(Q_S).
    A quadric of rank r in P^n has chi = (n - r + 1) + chi(smooth quadric in P^(r-1)); ranks are generic ranks, and
    every determinant above is a constant times powers of s, t and s + t."""
    import itertools

    s, t = sp.symbols("s t")
    G, z = baikov_gram(s, t)
    Z0, Z = sp.Symbol("Z0"), sp.symbols("Z1:5")
    terms = sp.Poly(G, *z).terms()

    def part(d, v):
        return sum(c * sp.prod([x ** e for x, e in zip(v, m)]) for m, c in terms if sum(m) == d)

    def qmat(expr, v):
        return sp.Matrix(len(v), len(v), lambda i, j: sp.diff(expr, v[i], v[j]) / 2)

    G2, G1 = part(2, Z), part(1, Z)
    Gbar = sp.expand(G2 + Z0 * G1 + Z0 ** 2 * part(0, Z))
    M2 = qmat(G2, Z)
    ker = M2.nullspace()
    out = {"rank_G2": M2.rank(), "kernel_is_P": len(ker) == 1 and all(sp.simplify(k / ker[0][0] - 1) == 0 for k in ker[0]),
           "G1_at_P": sp.factor(G1.subs({x: 1 for x in Z})), "det_Gbar": sp.factor(qmat(Gbar, (Z0,) + Z).det()),
           "conic_dets": [sp.factor(M2.extract([j for j in range(4) if j != i], [j for j in range(4) if j != i]).det())
                          for i in range(4)],
           "lines": {}, "corner_values": [sp.factor(G2.subs({Z[k]: int(k == l) for k in range(4)})) for l in range(4)]}
    for i, j in [(0, 2), (1, 3), (0, 1), (1, 2), (2, 3), (3, 0)]:
        a, b = [k for k in range(4) if k not in (i, j)]
        bq = sp.expand(G2.subs({Z[i]: 0, Z[j]: 0}))
        A, B, C = bq.coeff(Z[a], 2), bq.coeff(Z[a], 1).coeff(Z[b], 1), bq.coeff(Z[b], 2)
        entry = {"discriminant": sp.factor(B ** 2 - 4 * A * C), "end_coefficients": (sp.factor(A), sp.factor(C))}
        if (j - i) % 2:
            h = {Z[i]: 0, Z[j]: 0, Z[a]: -B, Z[b]: 2 * A}
            entry["double_root"] = (sp.factor(-B), sp.factor(2 * A))
            entry["derivatives"] = (sp.factor(sp.diff(G2, Z[i]).subs(h)), sp.factor(sp.diff(G2, Z[j]).subs(h)))
            plane = sp.expand(Gbar.subs({Z[i]: 0, Z[j]: 0}))
            entry["plane_rank"] = qmat(plane, (Z0, Z[a], Z[b])).rank()
            entry["plane_form"] = sp.factor(plane)
        out["lines"][(i + 1, j + 1)] = entry

    def chi_proj(r, n):
        return n + 1 if r == 0 else (n - r + 1) + ((r - 1) if (r - 1) % 2 == 0 else r)

    chis, total = {}, 0
    for S in itertools.chain.from_iterable(itertools.combinations(range(4), k) for k in range(5)):
        free = [k for k in range(4) if k not in S]
        g = sp.expand(G.subs({z[k]: 0 for k in S}))
        if not free:
            c = int(g == 0)
        else:
            Y = sp.symbols(f"Y0:{len(free) + 1}")
            PG = sp.Poly(g, *[z[k] for k in free])
            gh = sum(cf * Y[0] ** (2 - sum(e)) * sp.prod([Y[n + 1] ** e[n] for n in range(len(free))]) for e, cf in PG.terms())
            g2 = sum(cf * sp.prod([Y[n + 1] ** e[n] for n in range(len(free))]) for e, cf in PG.terms() if sum(e) == 2)
            c = chi_proj(qmat(gh, Y).rank(), len(free)) - chi_proj(qmat(g2, Y[1:]).rank(), len(free) - 1)
        chis[tuple(k + 1 for k in S)] = c
        total -= (-1) ** len(S) * c
    out["chi_strata"], out["chi"] = chis, total
    return out


# ---------------------------------------------------------------------------------------------------------------
# The hard-region cycle (GATE_6_PROOF, "The Baikov frame", part 13): the analytic part of each period at t = 0.

def hard_region_functional(n, p, S=1, T=1):
    """l(n)/pi^2: the eta^-1 coefficient of the analytic part at T = 0 of `window_box`(n) (level 0), exactly.

    Closing the one-fold Mellin-Barnes form to the right, the residues at w = k (the poles of Gamma(-w)) give the part
    of the period single-valued at t = 0 after a factor common to all forms (the analytic part); it is sigma_A(eta) times
    the period of the generator e_A of the mu_A summand of the local monodromy at t = 0, a holomorphic family of compact
    cycles (Lemma A). Only Gamma(lambda + k),
    lambda = 2 - |n| - eta, is singular, simply, so (nu = nu0 - n, (a)_k the rising factorial)

        l(n) = -pi^2/(|n|-1)! sum_{k+j=|n|-2} (nu2)_k (nu4)_k (nu1)_j (nu3)_j / (k! j!) T^k S^j,

    and l(n) = 0 for |n| <= 1. Every form with |n| = 2 has l = -pi^2. l vanishes on forms exact at eta = 0, so on the
    window's classes it is the Phi0-coordinate times l(Phi0) (`hard_region_check`). It is a polynomial in T, so it
    serves for T > S as well. p, S, T are rationals (Fraction or strings); returns a Fraction."""
    from fractions import Fraction

    p, S, T = Fraction(p), Fraction(S), Fraction(T)
    N = sum(n)
    if N <= 1:
        return Fraction(0)
    nu = [1 + p - n[0], 1 - p - n[1], 1 + p - n[2], 1 - p - n[3]]

    def rising(a, k):
        r = Fraction(1)
        for i in range(k):
            r *= a + i
        return r

    fact = lambda k: math.factorial(k)
    total = Fraction(0)
    for k in range(N - 1):
        j = N - 2 - k
        total += (rising(nu[1], k) * rising(nu[3], k) * rising(nu[0], j) * rising(nu[2], j)
                  / (fact(k) * fact(j)) * T ** k * S ** j)
    return -total / fact(N - 1)


def hard_region_part(n, eta, p, S, T, K: int = 40):
    """The analytic part of `window_box`(n) at T = 0 (residues at w = k) and the rest (the other right poles), for
    T < S, with the prefactor and the sign (-1)^|n|. Their sum is `window_box`(n). Use at 25 digits or more."""
    p = mp.mpmathify(p)
    nu = [1 + p - n[0], 1 - p - n[1], 1 + p - n[2], 1 - p - n[3]]
    D = 4 + 2 * mp.mpmathify(eta)
    lam = sum(nu) - D / 2
    S, T = mp.mpf(S), mp.mpf(T)

    def f(w):
        return (mp.gamma(-w) * mp.gamma(lam + w) * mp.gamma(nu[0] - lam - w) * mp.gamma(nu[2] - lam - w)
                * mp.gamma(nu[1] + w) * mp.gamma(nu[3] + w) * T ** w * S ** (-lam - w))

    right = [mp.mpf(k) for k in range(K)] + [nu[0] - lam + k for k in range(K)] + [nu[2] - lam + k for k in range(K)]
    left = [-lam - k for k in range(K + 10)] + [-nu[1] - k for k in range(K + 10)] + [-nu[3] - k for k in range(K + 10)]
    tiny = mp.mpf(10) ** (-(mp.mp.dps - 10))
    clusters = []
    for w0 in right:
        if not any(abs(w0 - c) < tiny for c in clusters):
            clusters.append(w0)
    analytic = rest = mp.mpf(0)
    for w0 in clusters:
        r = min(abs(w0 - x) for x in right + left if abs(w0 - x) > tiny) / 4
        v = -mp.quad(lambda th: f(w0 + r * mp.expj(th)) * r * mp.expj(th),
                     [0, mp.pi / 2, mp.pi, 3 * mp.pi / 2, 2 * mp.pi]) / (2 * mp.pi)
        if abs(w0 - mp.nint(mp.re(w0))) < tiny:
            analytic += v
        else:
            rest += v
    pref = mp.pi ** (D / 2) * mp.rgamma(D - sum(nu)) * (-1) ** sum(n)
    for x in nu:
        pref /= mp.gamma(x)
    return pref * analytic, pref * rest


def _solve_mod(cols, rhs, q):
    """Solve sum_i c_i cols[i] = rhs over F_q (sparse dicts). Returns (rank of cols, consistent, solution or None)."""
    keys = sorted(set().union(*[set(c) for c in cols], set(rhs)))
    m = len(cols)
    A = [[cols[i].get(k, 0) % q for i in range(m)] + [rhs.get(k, 0) % q] for k in keys]
    piv, r = [], 0
    for c in range(m + 1):
        pr = next((i for i in range(r, len(A)) if A[i][c]), None)
        if pr is None:
            continue
        A[r], A[pr] = A[pr], A[r]
        inv = pow(A[r][c], -1, q)
        A[r] = [v * inv % q for v in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c]:
                f = A[i][c]
                A[i] = [(a - f * b) % q for a, b in zip(A[i], A[r])]
        piv.append(c)
        r += 1
    if m in piv:
        return sum(1 for c in piv if c < m), False, None
    sol = [0] * m
    for i, c in enumerate(piv):
        sol[c] = A[i][m]
    return len(piv), True, sol


HARD_REGION_OUTER = ((2, 0, 0, 0), (0, 2, 0, 0), (0, 0, 2, 0), (0, 0, 0, 2), (2, 1, 0, 0), (1, 2, 0, 0), (2, 0, 1, 0),
                     (2, 1, 1, 1), (2, 0, 0, -1), (3, 0, 0, 0), (2, 2, 0, 0), (0, 1, 2, 0))


def hard_region_check(p="3/10", t="-17/10", N: int = 3, prime: int = IBP_PRIMES[1], outer=HARD_REGION_OUTER) -> dict:
    """Run 25's test (GATE_6_PROOF, part 13): the hard-region functional is a functional on H^4 at eta = 0.

    Reduce each level-0 window form (the 81 with n in [-1, 1]^4, and `outer`) at eta = 0, s = -1, into the five classes
    z^(p+1) w, v_p, tau_1, tau_2, Phi0 = z1 z2 z^p w over F_prime, and compare its Phi0-coordinate with
    l(F)/l(Phi0) (`hard_region_functional`, S = 1, T = -t). Prediction: equal for every form whose reduction lies in
    the span of the five. Returns the number that agree, the mismatches (n, coordinate, prediction), the forms that do
    not reduce into the five in this window, and l on the five classes and v_(p-1) (0 except on Phi0, where it is -1)."""
    import itertools
    from fractions import Fraction

    fo, tf = first_order_forms(p=p, s="-1", t=t), torsion_forms(p=p, s="-1", t=t)
    basis = {"w1": fo["omega1"], "v0": fo["v0"], "tau1": tf["tau1"], "tau2": tf["tau2"],
             "Phi0": {(1, 1, 0, 0): Fraction(1)}}
    tests = [tuple(n) for n in itertools.product((-1, 0, 1), repeat=4)] + [tuple(n) for n in outer]
    forms = dict(basis, **{"v-1": fo["v-1"]}, **{str(n): {n: Fraction(1)} for n in tests})
    S, T = Fraction(1), -Fraction(t)
    ell = {k: sum(c * hard_region_functional(m, p, S, T) for m, c in f.items()) for k, f in forms.items()}
    res = ibp_window(N=N, eta="0", p=p, s="-1", t=t, prime=prime, forms=forms)["form_residues"]
    names = list(basis)
    cols = [res[k] for k in names]
    agree, mismatch, unreduced = 0, [], []
    for n in tests:
        rank, ok, sol = _solve_mod(cols, res[str(n)], prime)
        if rank != 5:
            raise RuntimeError("the five classes have rank %d in this window" % rank)
        if not ok:
            unreduced.append(n)
            continue
        r = ell[str(n)] / ell["Phi0"]
        pred = r.numerator % prime * pow(r.denominator % prime, -1, prime) % prime
        if sol[names.index("Phi0")] == pred:
            agree += 1
        else:
            mismatch.append((n, sol[names.index("Phi0")], pred))
    return {"agree": agree, "mismatch": mismatch, "not_reducible": unreduced,
            "l_on_classes": {k: ell[k] for k in list(basis) + ["v-1"]}}


# ---------------------------------------------------------------------------------------------------------------
# The half-integers (GATE_6_PROOF, "The Baikov frame", part 14): concentration for eta in 1/2 + Z and p not in Z.

def _clean_factor(expr) -> bool:
    """True if expr is a nonzero constant times powers of s, t and s + t (symbols named s, t)."""
    s, t = sp.symbols("s t")
    f = sp.factor(expr)
    if f == 0:
        return False
    allowed = (s, t, s + t)
    return all(any(sp.expand(b - a) == 0 or sp.expand(b + a) == 0 for a in allowed) for b, _ in sp.factor_list(f)[1])


def _rank_certificate(M):
    """Generic rank of a symmetric matrix over Q(s, t), with a certificate: (rank, a nonzero minor of that size,
    whether that minor is clean and every larger minor vanishes identically)."""
    import itertools

    n = M.shape[0]
    for r in range(n, 0, -1):
        for rows in itertools.combinations(range(n), r):
            for cols in itertools.combinations(range(n), r):
                d = sp.factor(M.extract(list(rows), list(cols)).det())
                if d != 0:
                    larger = r == n or all(sp.expand(M.extract(list(R), list(C)).det()) == 0
                                           for R in itertools.combinations(range(n), r + 1)
                                           for C in itertools.combinations(range(n), r + 1))
                    return r, d, _clean_factor(d) and larger
    return 0, sp.Integer(0), True


def half_integer_data() -> dict:
    """The exact data behind Proposition K' (GATE_6_PROOF, "The Baikov frame", part 14), for symbolic s, t.

    corners: for each middle index b (the corner z_(b-1) = z_b = z_(b+1) = 0, a point of Gbar), whether it is a single
      point, dG/dz_b there (the other partials vanish), the quadratic form Q_c = G(z_b = 0) in coordinates
      (z_(b-1), z_(b+1), w) centred at the corner (homogeneous of rank 3), its ranks on the two planes (1: each plane is
      tangent to the cone), Q_c(0, 0, 1), and the discriminants of Q_c(1, x, y) and Q_c(x, 1, y) in y (multiples of x).
    edges: for each adjacent pair (i, i+1), whether dG/dz_i on the edge line vanishes exactly at the corner with middle
      z_(i+1), and dG/dz_(i+1) exactly at the corner with middle z_i (nonconstant affine functions).
    opposite_conics, divisor_ranks: ranks of Gbar on {Z_1 = Z_3 = 0}, {Z_2 = Z_4 = 0} (3) and on {Z_i = 0} (3).
    chi_Y, chi_H_Y: Euler characteristics of Y = Gbar minus the D_i and of the cone at infinity minus the four conics,
      by inclusion-exclusion from exact ranks (0 and 3).
    ok: every item as stated, with every determinant a nonzero constant times powers of s, t, s + t."""
    import itertools

    s, t = sp.symbols("s t")
    G, z = baikov_gram(s, t)
    w, x, y, u = sp.symbols("w x y u")

    def qmat(expr, v):
        return sp.Matrix(len(v), len(v), lambda i, j: sp.diff(expr, v[i], v[j]) / 2)

    ok = True
    corners, centre = {}, {}
    for b in range(4):
        a, c, d = (b - 1) % 4, (b + 1) % 4, (b + 2) % 4
        A2, A1, A0 = sp.Poly(sp.expand(G.subs({z[a]: 0, z[b]: 0, z[c]: 0})), z[d]).all_coeffs()
        r0 = sp.factor(-A1 / (2 * A2))
        centre[b] = {z[a]: 0, z[b]: 0, z[c]: 0, z[d]: r0}
        grad = [sp.factor(sp.diff(G, z[k]).subs(centre[b])) for k in range(4)]
        Qc = sp.expand(G.subs(z[b], 0).subs(z[d], r0 + w))
        rk = _rank_certificate(qmat(Qc, (z[a], z[c], w)))
        ra = _rank_certificate(qmat(Qc.subs(z[a], 0), (z[c], w)))
        rc = _rank_certificate(qmat(Qc.subs(z[c], 0), (z[a], w)))
        top = sp.factor(Qc.subs({z[a]: 0, z[c]: 0, w: 1}))
        discs = [sp.factor(sp.discriminant(sp.Poly(Qc.subs({z[a]: 1, z[c]: x, w: y}), y))),
                 sp.factor(sp.discriminant(sp.Poly(Qc.subs({z[c]: 1, z[a]: x, w: y}), y)))]
        good = (sp.factor(A1 ** 2 - 4 * A2 * A0) == 0 and _clean_factor(grad[b])
                and all(grad[k] == 0 for k in range(4) if k != b)
                and all(sum(m) == 2 for m in sp.Poly(Qc, z[a], z[c], w).monoms())
                and rk[0] == 3 and rk[2] and ra[0] == 1 and ra[2] and rc[0] == 1 and rc[2] and _clean_factor(top)
                and all(sp.Poly(dd, x).monoms() == [(1,)] and _clean_factor(sp.Poly(dd, x).coeffs()[0]) for dd in discs))
        ok &= good
        corners[b + 1] = {"point": centre[b], "dG": grad[b], "Q_c": sp.factor(Qc), "rank": rk[0],
                          "plane_ranks": (ra[0], rc[0]), "Q_c(0,0,1)": top, "discriminants": discs, "ok": good}
    edges = {}
    for i in range(4):
        j = (i + 1) % 4
        k1, k2 = [k for k in range(4) if k not in (i, j)]
        gp = sp.expand(G.subs({z[i]: 0, z[j]: 0}))
        sol = sp.solve([sp.diff(gp, z[k1]), sp.diff(gp, z[k2])], [z[k1], z[k2]], dict=True)[0]
        free = [v for v in (z[k1], z[k2]) if v not in sol][0]
        line = {free: u, **{kk: vv.subs(free, u) for kk, vv in sol.items()}}
        res = []
        for var, mid in ((i, j), (j, i)):
            f = sp.expand(sp.diff(G, z[var]).subs({z[i]: 0, z[j]: 0}).subs(line))
            roots = sp.solve(f, u)
            at = {kk: vv.subs(u, roots[0]) for kk, vv in line.items()} if len(roots) == 1 else {}
            res.append(sp.Poly(f, u).degree() == 1 and bool(at)
                       and all(sp.simplify(at[kk] - centre[mid][kk]) == 0 for kk in at))
        good = sp.simplify(gp.subs(line)) == 0 and all(res)
        ok &= good
        edges[(i + 1, j + 1)] = {"restriction": sp.factor(gp), "line": line, "ok": good}

    Z0, Z = sp.Symbol("Z0"), sp.symbols("Z1:5")
    terms = sp.Poly(G, *z).terms()
    G2 = sum(cf * sp.prod([v ** e for v, e in zip(Z, m)]) for m, cf in terms if sum(m) == 2)
    Gbar = sp.expand(G2 + Z0 * sum(cf * sp.prod([v ** e for v, e in zip(Z, m)]) for m, cf in terms if sum(m) == 1)
                     + Z0 ** 2 * sum(cf for m, cf in terms if sum(m) == 0))
    conics = {}
    for (i, j) in ((0, 2), (1, 3)):
        rk = _rank_certificate(qmat(Gbar.subs({Z[i]: 0, Z[j]: 0}), [Z0] + [Z[k] for k in range(4) if k not in (i, j)]))
        conics[(i + 1, j + 1)] = rk[0]
        ok &= rk[0] == 3 and rk[2]
    dranks = {}
    for i in range(4):
        rk = _rank_certificate(qmat(Gbar.subs(Z[i], 0), [Z0] + [Z[k] for k in range(4) if k != i]))
        dranks[i + 1] = rk[0]
        ok &= rk[0] == 3 and rk[2]

    def chi_proj(r, n):
        return 0 if n < 0 else (n + 1 if r == 0 else (n - r + 1) + ((r - 1) if (r - 1) % 2 == 0 else r))

    def chi_minus_union(quadric, v):
        """chi of {quadric = 0} in P(v) minus the coordinate hyperplanes v_1, ..., v_m (v_0 = Z0 excluded if present)."""
        idx = [k for k in range(len(v)) if v[k] != Z0]
        rk = _rank_certificate(qmat(quadric, v))
        total = chi_proj(rk[0], len(v) - 1)
        good = rk[2]
        for m in range(1, len(idx) + 1):
            for S in itertools.combinations(idx, m):
                rest = [v[k] for k in range(len(v)) if k not in S]
                if len(rest) == 0:
                    continue
                rs = _rank_certificate(qmat(sp.expand(quadric.subs({v[k]: 0 for k in S})), rest))
                good &= rs[2]
                total -= (-1) ** (m + 1) * chi_proj(rs[0], len(rest) - 1)
        return total, good

    chi_Y, gY = chi_minus_union(Gbar, [Z0] + list(Z))
    chi_H, gH = chi_minus_union(G2, list(Z))
    ok &= gY and gH and chi_Y == 0 and chi_H == 3
    return {"corners": corners, "edges": edges, "opposite_conics": conics, "divisor_ranks": dranks,
            "chi_Y": chi_Y, "chi_H_Y": chi_H, "ok": bool(ok)}


class _FiniteField:
    """F_(ell^r) by discrete logarithms to a primitive element (ZERO = Q - 1 marks 0); addition by Zech logarithms.
    The character psi of F_ell^* of order N is psi(g) = exp(2 pi i/N), g the least primitive root mod ell, and on
    F_(ell^r) it is psi o Norm; kchar gives the exponent of exp(2 pi i/N)."""

    def __init__(self, ell: int, r: int):
        import itertools
        import numpy as np

        self.ell, self.r, self.Q = ell, r, ell ** r
        self.M = self.ZERO = self.Q - 1
        g0 = next(g for g in range(2, ell) if all(pow(g, (ell - 1) // q, ell) != 1 for q in sp.primefactors(ell - 1)))
        if r == 1:
            exp = [pow(g0, k, ell) for k in range(self.M)]
        else:
            for cs in itertools.product(range(ell), repeat=r):  # x^r + sum cs_i x^i, primitive
                if cs[0] == 0:
                    continue
                cur, exp, primitive = [1] + [0] * (r - 1), [], True
                for k in range(self.M):
                    code = sum(dg * ell ** i for i, dg in enumerate(cur))
                    if k and code == 1:
                        primitive = False
                        break
                    exp.append(code)
                    top = cur[-1]
                    cur = [0] + cur[:-1]
                    cur = [(cur[i] - top * cs[i]) % ell for i in range(r)]
                if primitive and sum(dg * ell ** i for i, dg in enumerate(cur)) == 1:
                    break
        self.exp = np.array(exp, dtype=np.int64)
        self.log = np.full(self.Q, self.ZERO, dtype=np.int64)
        self.log[self.exp] = np.arange(self.M)
        pw = ell ** np.arange(r)
        digits = (np.arange(self.Q)[:, None] // pw[None, :]) % ell
        self.zech = self.log[((digits[self.exp] + digits[1][None, :]) % ell) @ pw]
        gamma = int(self.exp[self.M // (ell - 1)])  # the norm of the primitive element, in F_ell
        self.ind = next(j for j in range(ell - 1) if pow(g0, j, ell) == gamma)

    def const(self, c: int) -> int:
        c %= self.ell
        return self.ZERO if c == 0 else int(self.log[c])

    def add(self, a, b):
        import numpy as np

        zk = self.zech[(b - a) % self.M]
        res = np.where(zk == self.ZERO, self.ZERO, (a + zk) % self.M)
        return np.where(a == self.ZERO, b, np.where(b == self.ZERO, a, res))

    def mul(self, a, b):
        import numpy as np

        return np.where((a == self.ZERO) | (b == self.ZERO), self.ZERO, (a + b) % self.M)

    def kchar(self, a, N: int):
        return (a * self.ind) % N

    def evaluate(self, terms, logs):
        import numpy as np

        acc = None
        for c, m in terms:
            term = self.const(c) + sum(e * v for v, e in zip(logs, m) if e)
            term = np.asarray(term) % self.M
            zero = np.zeros(term.shape, dtype=bool)
            for v, e in zip(logs, m):
                if e:
                    zero |= np.asarray(v) == self.ZERO
            term = np.where(zero, self.ZERO, term)
            acc = term if acc is None else self.add(acc, term)
        return acc


def _gram_mod(ell: int, s, t) -> dict:
    """16 G with (s, t) reduced mod ell, split by degree: {d: [(coefficient, exponent)]}."""
    from fractions import Fraction

    S, T = sp.symbols("S T")
    G, z = baikov_gram(S, T)
    sv, tv = [Fraction(v).numerator * pow(Fraction(v).denominator, -1, ell) % ell for v in (s, t)]
    if sv * tv * (sv + tv) % ell == 0:
        raise ValueError("st(s+t) = 0 mod ell")
    parts = {0: [], 1: [], 2: []}
    for m, c in sp.Poly(sp.expand(16 * G), *z).terms():
        cv = int(sp.sympify(c).subs({S: sv, T: tv})) % ell
        if cv:
            parts[sum(m)].append((cv, m))
    return parts


def character_sum(space: str, ell: int, r: int, s, t, exponents, N: int, eG: int = 0, method: str = "brute") -> list:
    """S_r = sum over X(F_(ell^r)) of psi^e1(z1) psi^e2(z2) psi^e3(z3) psi^e4(z4) psi^eG(16 G), exactly, as a histogram h
    (S_r = sum_k h[k] exp(2 pi i k/N)); N divides ell - 1 (part 14's checks; Grothendieck-Lefschetz).

    space "Y": projective points of Gbar with Z_1..Z_4 != 0 (Z_0 free), eG = 0, sum of exponents 0 mod N.
    space "H_Y": points of the cone at infinity G_2 = 0 in P^3 with Z_1..Z_4 != 0, eG = 0.
    space "U_B": z in (F^*)^4 with G(z) != 0; method "brute" sums over all z, method "table" tabulates the z4 sum for
      every (B, C) in G = A z4^2 + B z4 + C (cost Q^3 instead of Q^4)."""
    import numpy as np

    F = _FiniteField(ell, r)
    parts = _gram_mod(ell, s, t)
    e = [x % N for x in exponents]
    h = np.zeros(N, dtype=np.int64)
    nz = np.arange(F.M)
    half = F.M // 2

    def tally(k, wts):
        h[:] += np.bincount(np.asarray(k).ravel() % N, weights=np.asarray(wts).ravel(), minlength=N).astype(np.int64)

    if space == "Y":
        if sum(e) % N or eG:
            raise ValueError("Y needs exponents summing to 0 mod N and eG = 0")
        m4G0 = (F.const(-4) + F.const(parts[0][0][0])) % F.M
        Z3, Z4 = [a.ravel() for a in np.meshgrid(nz, nz, indexing="ij")]
        one = np.zeros_like(Z3)
        for z2 in range(F.M):
            v = [one, np.full_like(Z3, z2), Z3, Z4]
            g2, g1 = F.evaluate(parts[2], v), F.evaluate(parts[1], v)
            disc = F.add(F.mul(g1, g1), F.mul(np.full_like(g2, m4G0), g2))  # Z0 roots: 1 + quadratic character
            quad = np.where(disc == F.ZERO, 0, np.where(disc % 2 == 0, 1, -1))
            tally(e[1] * F.kchar(z2, N) + e[2] * F.kchar(Z3, N) + e[3] * F.kchar(Z4, N), 1 + quad)
        return h.tolist()
    if space == "H_Y":
        if sum(e) % N or eG:
            raise ValueError("H_Y needs exponents summing to 0 mod N and eG = 0")
        lA = F.const([c for c, m in parts[2] if m[3] == 2][0])
        Bt = [(c, m) for c, m in parts[2] if m[3] == 1]
        Ct = [(c, m) for c, m in parts[2] if m[3] == 0]
        m4A, inv2A = (F.const(-4) + lA) % F.M, (-(F.const(2) + lA)) % F.M
        rows = max(1, 2 ** 22 // F.M)
        for start in range(0, F.M, rows):
            Z2, Z3 = [a.ravel() for a in np.meshgrid(nz[start:start + rows], nz, indexing="ij")]
            v = [np.zeros_like(Z2), Z2, Z3, np.zeros_like(Z2)]
            B, C = F.evaluate(Bt, v), F.evaluate(Ct, v)
            disc = F.add(F.mul(B, B), F.mul(np.full_like(C, m4A), C))
            negB = np.where(B == F.ZERO, F.ZERO, (B + half) % F.M)
            kb = e[1] * F.kchar(Z2, N) + e[2] * F.kchar(Z3, N)
            m0 = disc == F.ZERO
            root = F.mul(negB[m0], np.full(int(m0.sum()), inv2A))
            keep = root != F.ZERO
            tally((kb[m0] + e[3] * F.kchar(root, N))[keep], np.ones(int(keep.sum())))
            m2 = (disc != F.ZERO) & (disc % 2 == 0)
            for sign in (0, half):
                root = F.mul(F.add(negB[m2], (disc[m2] // 2 + sign) % F.M), np.full(int(m2.sum()), inv2A))
                keep = root != F.ZERO
                tally((kb[m2] + e[3] * F.kchar(root, N))[keep], np.ones(int(keep.sum())))
        return h.tolist()
    if space != "U_B":
        raise ValueError(space)
    allterms = parts[0] + parts[1] + parts[2]
    if method == "brute":
        Z3, Z4 = [a.ravel() for a in np.meshgrid(nz, nz, indexing="ij")]
        for z1 in range(F.M):
            for z2 in range(F.M):
                g = F.evaluate(allterms, [np.full_like(Z3, z1), np.full_like(Z3, z2), Z3, Z4])
                keep = g != F.ZERO
                k = (e[0] * F.kchar(z1, N) + e[1] * F.kchar(z2, N) + e[2] * F.kchar(Z3, N) + e[3] * F.kchar(Z4, N)
                     + eG * F.kchar(g, N))
                tally(k[keep], np.ones(int(keep.sum())))
        return h.tolist()
    lA = F.const([c for c, m in allterms if m[3] == 2][0])
    Bt = [(c, (m[0], m[1], m[2], 0)) for c, m in allterms if m[3] == 1]
    Ct = [(c, m) for c, m in allterms if m[3] == 0]
    Q = F.Q
    J = np.zeros(Q * Q * N, dtype=np.int64)
    bb, cc = [a.ravel() for a in np.meshgrid(np.arange(Q), np.arange(Q), indexing="ij")]
    for z4 in range(F.M):
        val = F.add(F.add(np.full_like(bb, (lA + 2 * z4) % F.M), F.mul(bb, np.full_like(bb, z4))), cc)
        keep = val != F.ZERO
        k = (e[3] * F.kchar(z4, N) + eG * F.kchar(val, N)) % N
        J += np.bincount(((bb * Q + cc) * N + k)[keep], minlength=Q * Q * N)
    J = J.reshape(Q, Q, N)
    Z2, Z3 = [a.ravel() for a in np.meshgrid(nz, nz, indexing="ij")]
    for z1 in range(F.M):
        v = [np.full_like(Z2, z1), Z2, Z3, np.zeros_like(Z2)]
        B, C = F.evaluate(Bt, v), F.evaluate(Ct, v)
        kz = e[0] * F.kchar(z1, N) + e[1] * F.kchar(Z2, N) + e[2] * F.kchar(Z3, N)
        Jrows = J[B, C]
        for kk in range(N):
            tally(kz + kk, Jrows[:, kk])
    return h.tolist()


def reciprocal_l_function(hists, N: int) -> list:
    """P(T) = exp(-sum_r S_r T^r / r) mod T^(R+1), exactly in Q(zeta_N) (polynomials in X modulo the cyclotomic
    polynomial), from the histograms of S_1..S_R. If H_c is concentrated in one even degree with dimension d, P is the
    characteristic polynomial det(1 - F T) there, of degree d."""
    X = sp.Symbol("X")
    Phi = sp.Poly(sp.cyclotomic_poly(N, X), X, domain="QQ")
    S = [sp.Poly(sum(int(c) * X ** k for k, c in enumerate(hh)), X, domain="QQ").rem(Phi) for hh in hists]
    P = [sp.Poly(1, X, domain="QQ")]
    for n in range(1, len(S) + 1):
        acc = sp.Poly(0, X, domain="QQ")
        for k in range(1, n + 1):
            acc = acc + S[k - 1] * P[n - k]
        P.append((acc * sp.Rational(-1, n)).rem(Phi))
    return P


def l_function_weights(P, N: int, ell: int, degree: int = 3, dps: int = 50) -> list:
    """|alpha| / ell for the reciprocal roots alpha of 1 + P_1 T + ... + P_degree T^degree (zeta_N = exp(2 pi i/N))."""
    with mp.workdps(dps):
        zeta = mp.exp(2j * mp.pi / N)
        c = [sum(mp.mpf(sp.Rational(cf).p) / sp.Rational(cf).q * zeta ** k for (k,), cf in zip(Pk.monoms(), Pk.coeffs()))
             if not Pk.is_zero else mp.mpc(0) for Pk in P[:degree + 1]]
        roots = mp.polyroots(list(reversed(c)), maxsteps=200, extraprec=200)
        return [float(abs(1 / rt) / ell) for rt in roots]


# The integers (GATE_6_PROOF, "The Baikov frame", part 15): at eta in Z the twist of G is -1, and the double cover
# w^2 = 16 G removes it. The functions below give the exact data used there and the registered finite-field fit.

def integer_eta_data() -> dict:
    """Part 15, run 27, E (symbolic s, t): the double cover w^2 = 16 Gbar of P^4 is a smooth quadric; 16 G is a
    paraboloid in affine coordinates; Z_0 restricted to the quadric has a nondegenerate critical point at the vertex
    (w = 0, Z = P); and the kernels of the Gram form restricted to the coordinate subspaces {Z_i = 0, i in I} are
    exactly: P (I = {0}), the corners (I = {i} and the consecutive triples), the adjacent edge lines (dimension 2)
    and their points at infinity (I = {0, i, i+1}). These are the only places where the boundary of the quadric
    fails to have normal crossings."""
    import itertools

    s, t = sp.symbols("s t")
    G, z = baikov_gram(s, t)
    Z = sp.symbols("Z0:5")
    G16 = sp.expand(16 * G)
    Gbar = sp.expand(Z[0] ** 2 * G16.subs({z[i]: Z[i + 1] / Z[0] for i in range(4)}))
    Mat = sp.Matrix(5, 5, lambda i, j: sp.Rational(1, 2) * sp.diff(Gbar, Z[i], Z[j]))
    det6 = sp.factor(-Mat.det())
    d1, d2 = z[0] - z[2], z[1] - z[3]
    cp = (z[0] + z[2]) - (z[1] + z[3]) + (t - s) / 2
    mp_ = (z[0] + z[1] + z[2] + z[3]) / 2 - (s + t) / 8
    paraboloid = sp.expand(G16 - (t * (s + t) * d1 ** 2 + s * (s + t) * d2 ** 2 - s * t * cp ** 2
                                  - 2 * s * t * (s + t) * mp_)) == 0
    w, y2, y3, y4 = sp.symbols("w y2 y3 y4")
    G2 = sp.expand(Gbar.subs(Z[0], 0))
    loc = sp.expand(w ** 2 - G2.subs({Z[1]: 1, Z[2]: 1 + y2, Z[3]: 1 + y3, Z[4]: 1 + y4}))
    hess = sp.factor(sp.hessian(loc, (w, y2, y3, y4)).subs({w: 0, y2: 0, y3: 0, y4: 0}).det())
    g1P = sp.factor(sp.diff(Gbar, Z[0]).subs({Z[0]: 0, Z[1]: 1, Z[2]: 1, Z[3]: 1, Z[4]: 1}))
    kernels = {}
    for k in range(1, 5):
        for I in itertools.combinations(range(5), k):
            J = [j for j in range(5) if j not in I]
            kernels[I] = len(Mat.extract(J, J).nullspace())

    def expected(I):
        nz = sorted(i for i in I if i)
        adj = len(nz) == 2 and (nz[1] - nz[0]) % 4 in (1, 3)
        if I == (0,) or (0 not in I and len(I) in (1, 3)) or (0 in I and len(I) == 3 and adj):
            return 1
        return 2 if (0 not in I and len(I) == 2 and adj) else 0

    ok = (_clean_factor(det6) and paraboloid and _clean_factor(hess) and _clean_factor(g1P)
          and all(kernels[I] == expected(I) for I in kernels))
    return {"det": det6, "paraboloid": paraboloid, "vertex_hessian": hess, "G1_at_P": g1P,
            "kernels": {I: v for I, v in kernels.items() if v}, "ok": ok}


def integer_eta_fit(hists, ell: int, N: int) -> list:
    """Part 15, run 27, F: all (eps, {d}, {g}), exponents in mu_M (M = lcm(4, 2N)), with
    S_r = (eps q^3)^r - sum_{k<=3} (d_k q^2)^r + sum_{j<=5} (g_j q)^r for every r (q = ell^r), exactly.
    hists[r-1] is the histogram of S_r at eta = 0 in character_sum's convention (index mod N)."""
    import itertools

    M = math.lcm(4, 2 * N)
    phi = int(sp.totient(M))
    x = sp.Symbol("x")
    Phi = sp.Poly(sp.cyclotomic_poly(M, x), x, domain="ZZ")
    red = []
    for a in range(M):
        v = [int(c) for c in reversed(sp.Poly(x ** a, x, domain="ZZ").rem(Phi).all_coeffs())]
        red.append(v + [0] * (phi - len(v)))

    def vec(pairs):
        out = [0] * phi
        for a, c in pairs:
            for i, u in enumerate(red[a % M]):
                out[i] += c * u
        return out

    R = len(hists)
    S = [vec([((M // N) * k, int(c)) for k, c in enumerate(h)]) for h in hists]
    table = {}
    for g in itertools.combinations_with_replacement(range(M), 5):
        key = tuple(tuple(vec([(gi * r, 1) for gi in g])) for r in range(1, R + 1))
        table.setdefault(key, []).append(g)
    found = []
    for eps in range(M):
        for d in itertools.combinations_with_replacement(range(M), 3):
            key = []
            for r in range(1, R + 1):
                q = ell ** r
                res = [a - q ** 3 * b + q ** 2 * c for a, b, c in zip(S[r - 1], vec([(eps * r, 1)]),
                                                                      vec([(di * r, 1) for di in d]))]
                if any(v % q for v in res):
                    break
                key.append(tuple(v // q for v in res))
            else:
                found.extend((eps, d, g) for g in table.get(tuple(key), []))
    return found
