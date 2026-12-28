"""The near-end tube families of hypothesis (T) and the symmetry g (GATE_6_PROOF, section 6, The Baikov frame,
part 13, item 5: Proposition T* and run 37).

Chart (s = -1, t = -T; Lemma T1 with the Baikov frame of part 1): x_par = alpha p1 + beta p2 + kappa e1, sigma = nu^2,
z1 = -beta (1 + y), z2 = -beta y, z3 = (1 - beta) x y, z4 = -T (1 - beta) - alpha (T + beta) - rho + c kappa,
alpha = y (x + beta - beta x), rho = beta (1 - beta)(1 - x) y, kappa = sqrt(rho) t (|t| <= 1 on the transverse
segment), sigma = rho - kappa^2, G = -T (T + 1) sigma / 4, c = 2 sqrt(T (T + 1))."""
import sympy as sp

T, b, y, x, t = sp.symbols("T beta y x t")
z1, z2, z3, z4 = sp.symbols("z1:5")


def chart(Tv, be, yy, xx, tt):
    c = 2 * sp.sqrt(Tv * (Tv + 1))
    al = yy * (xx + be - be * xx)
    rho = be * (1 - be) * (1 - xx) * yy
    ka = sp.sqrt(rho) * tt
    z = (-be * (1 + yy), -be * yy, (1 - be) * xx * yy, -Tv * (1 - be) - al * (Tv + be) - rho + c * ka)
    return z, rho, rho - ka**2


def gram(Tv):
    """G as a polynomial in z, from the inverse of the Baikov-frame map."""
    c = 2 * sp.sqrt(Tv * (Tv + 1))
    be = z2 - z1
    al = z3 - z2
    ka = (z4 - z2 + Tv - Tv * be + al * Tv) / c
    return sp.expand(sp.cancel(sp.together(-Tv * (Tv + 1) * (-z2 - al * be - ka**2) / 4)))


def test_near_end_tail_meets_far_propagator():
    """Run 37, S3b: on tau_beta x tau_y x ell the far propagator vanishes at a point of the chain where z1, z2, z3 and
    sigma do not, so the literal family A~_c is not a twisted chain in U_B. The control: at points of the compact piece
    S_R x S_R x ell, z4 has no zero on the transverse segment."""
    Tv, be, yy, xx = sp.Integer(3), sp.Rational(1, 2), sp.Integer(3), sp.Integer(-1)
    (Z1, Z2, Z3, Z4), rho, _ = chart(Tv, be, yy, xx, t)
    roots = sp.solve(sp.Eq(Z4, 0), t)
    assert roots == [sp.sqrt(2) / 4]
    t0 = roots[0]
    (Z1, Z2, Z3, Z4), rho, sigma = chart(Tv, be, yy, xx, t0)
    assert sp.simplify(Z4) == 0 and rho > 0 and abs(t0) <= 1
    assert all(sp.simplify(v) != 0 for v in (Z1, Z2, Z3, sigma)) and sp.nsimplify(sigma) == sp.Rational(21, 16)
    # the compact piece (R = 1/10): z4 is affine in t, its root t0 must not be real in [-1, 1]
    R = sp.Rational(1, 10)
    for k in range(8):
        for m in range(8):
            be, yy = R * sp.exp(2 * sp.pi * sp.I * k / 8), R * sp.exp(2 * sp.pi * sp.I * m / 8)
            for xx in (sp.Integer(-1), sp.I, -sp.I, sp.exp(sp.I * sp.pi / 3)):
                (_, _, _, Z4), _, _ = chart(Tv, be, yy, xx, t)
                a0, a1 = Z4.subs(t, 0), sp.diff(Z4, t)
                r = complex(sp.N(-a0 / a1, 30))
                assert not (abs(r.imag) < 1e-12 and abs(r.real) <= 1), (k, m, xx, r)


def test_symmetry_g_on_the_baikov_space():
    """Proposition T*, proof of 2: g acts by z_i -> z_(i+2); it preserves G and z and reverses sigma_a. Also the chart
    gives G = -T (T + 1) sigma / 4, and the vertex data of the regularisation check (G_2(P) = 0, G_1(P) = T(T+1)/4)."""
    G = gram(T)
    swap = {z1: z3, z2: z4, z3: z1, z4: z2}
    assert sp.expand(G.xreplace(swap) - G) == 0
    s_, t_ = -1, -T
    sig1, sig2 = (z1 - z3) / s_, (z2 - z4) / t_
    assert sp.simplify(sig1.xreplace(swap) + sig1) == 0 and sp.simplify(sig2.xreplace(swap) + sig2) == 0
    zc = z2 * z4 / (z1 * z3 * T)
    assert sp.simplify(zc.xreplace(swap) - zc) == 0
    zz, rho, sigma = chart(T, b, y, x, t)
    assert sp.simplify(G.subs(dict(zip((z1, z2, z3, z4), zz))) + T * (T + 1) * sigma / 4) == 0
    P = sp.Poly(G, z1, z2, z3, z4)
    G2 = sum(cf * sp.prod([v**e for v, e in zip((z1, z2, z3, z4), m)]) for m, cf in P.terms() if sum(m) == 2)
    G1 = sum(cf * sp.prod([v**e for v, e in zip((z1, z2, z3, z4), m)]) for m, cf in P.terms() if sum(m) == 1)
    one = {z1: 1, z2: 1, z3: 1, z4: 1}
    assert sp.simplify(G2.subs(one)) == 0
    assert sp.simplify(G1.subs(one) - T * (T + 1) / 4) == 0
    # a control that must fail: a wrong relabelling (z1 <-> z2) does not preserve G
    assert sp.expand(G.xreplace({z1: z2, z2: z1}) - G) != 0
