import mpmath as mp
import sympy as sp

from geocusp import twisted_basis as tb


def test_twisted_cohomology_has_dimension_three():
    """The critical points of log u number 3 (prediction fixed before the first run; it held in all four draws),
    for generic exponents and for those of z^p. This is the signed Euler characteristic. It equals dim H^4 only for
    non-resonant exponents; the count is also 3 at eta = 0, where they are resonant, so this test does not check
    non-resonance."""
    gamma = sp.Rational(178, 291)
    assert tb.critical_point_count(gamma, [sp.Rational(-83, 89), sp.Rational(29, 89), sp.Rational(-27, 89), sp.Rational(76, 89)]) == 3
    p = sp.Rational(-14, 83)
    assert tb.critical_point_count(sp.Rational(-49, 100), [-1 - p, -1 + p, -1 - p, -1 + p]) == 3   # eta = 0.01


def test_double_pole_is_four_M_for_every_power():
    """The double pole of the analytically continued period of z^q w is 4 M[z^q] in the normalisation of q = 0,
    at q = p - 1, p, p + 1 (the first run: q = p - 2 .. p + 2, to 1e-11). Criterion fixed before the run: 1e-6."""
    p = 0.13 + 0.07j
    for k in (-1, 0, 1):
        assert abs(tb.double_pole_ratio(p + k, etas=("4e-3", "2e-3", "1e-3")) - 1) < 1e-6


def test_power_basis_is_independent():
    """z^(p-1) w, z^p w, z^(p+1) w are independent in twisted cohomology. The first run's criterion, the determinant
    over the product of the column norms, failed (6e-8 and 7e-13): the column norms grow like eta^-3, so that ratio
    falls like eta^5 whatever the rank. The second run's criteria, fixed before it: the determinant is the same at
    60 and 30 digits to 1e-20, and is above 1e-20 of the product of the row norms. (That ratio is proportional to
    eta; that frame is not holomorphic in eta, so this tests nothing either way. At eta = 0 the three forms do span a
    single class (`test_power_forms_collapse_at_eta_zero`).)"""
    for eta in ("1e-2", "1e-3"):
        rep = tb.power_basis_determinant(eta=eta)
        assert rep["precision_change"] < 1e-20
        assert rep["det_over_rows"] > 1e-20


def test_baikov_space_is_the_reduced_space():
    """The map (iii) of GATE_6_PROOF, "The Baikov frame": Lemma P's reduced space is the Baikov space. Exact: z_i - z_1
    linear, Jacobian -2 sqrt(T(T+1)), G = -T(T+1) sigma/4, a polynomial inverse, the cusps on G = 0, G a perfect square
    on the four planes {z_i = z_(i+1) = 0}, the null line x1 x2 inside {z1 = z2 = 0, G = 0} (predictions fixed before
    the run; all held). Numerically, against `twisted_cycle.chain_point_boundary` at 40 digits: the registered run
    (bound 1e-30) failed at 8.6e-16 because it passed T as a binary float to that function and as an exact rational to
    G; rerun with T as a decimal string, 2e-39 at most. This test is a reduced version of the rerun (2 values of T,
    6 points each)."""
    import mpmath as mp
    import numpy as np
    from geocusp import twisted_cycle as tc

    r = tb.baikov_map_identities()
    T, c = sp.symbols("T c")
    assert r["differences_linear"] and r["G_minus_prediction"] == 0 and r["inverse"] is not None
    assert sp.simplify(r["jacobian"] + 2 * c) == 0
    assert all(g == 0 for g in r["G_at_cusps"])
    for g in r["G_on_edge_planes"].values():
        num = sp.factor(g * 16)
        assert num.is_Pow and num.exp == 2
    zl, gl = r["null_line_x1x2"]
    assert zl[0] == 0 and zl[1] == 0 and gl == 0
    rng = np.random.default_rng(11)
    dps0 = mp.mp.dps          # chain_point_boundary sets the global precision; restore it afterwards
    for Ts in ("0.6", "5.59"):
        Gs, zs = tb.baikov_gram(sp.Integer(-1), -sp.Rational(Ts))
        Gf = sp.lambdify(zs, Gs, "mpmath")
        for _ in range(6):
            a, b, rho = (complex(rng.normal(), rng.normal()) for _ in range(3))
            th, t = complex(rng.uniform(0, 3), rng.normal() * .3), complex(rng.uniform(-1, 1), rng.normal() * .3)
            out = tc.chain_point_boundary(a, b, rho, T=Ts, theta=mp.mpmathify(th), t=mp.mpmathify(t), dps=40)
            with mp.workdps(40):
                z = [-2 * out[k] for k in ("T1", "T2", "T3", "T4")]
                sigma = mp.mpmathify(rho) * mp.sin(mp.mpmathify(th)) ** 2
                Tm = mp.mpf(Ts)
                assert abs(Gf(*z) + Tm * (Tm + 1) * sigma / 4) <= mp.mpf("1e-30") * (abs(sigma) + 1)
    mp.mp.dps = dps0


def test_tube_family_is_the_torus_at_eta_zero():
    """The tube as a twisted cycle (ii): T(eta) = (e^(2 pi i eta) - 1)^2 (A_beta x A_y x l) in Theorem T's model is
    closed for eta != 0 and equals the torus at eta = 0; its period tends to P_0 = (2 pi i)^3 M[z^0.2]. Criterion fixed
    before the run: within 30 eta (measured: 6.3 eta at eta = 1e-2, 1e-3, 1e-4)."""
    import numpy as np
    from geocusp import twisted_cycle as tc

    P0 = (2j * np.pi) ** 3 * np.sin(np.pi * .2) / (np.pi * .2)
    for eta in (1e-2, 1e-3):
        d = tc.decomposition(lambda L: np.exp(.2 * L), eta)
        e1 = np.exp(2j * np.pi * eta) - 1
        period = d["torus"] + e1 * sum(d["one_circle"]) + e1 ** 2 * d["no_circle"]
        assert abs(period - P0) <= 30 * eta * abs(P0)


def test_renormalised_local_frame():
    """The determinant of the frame of local solutions over its row norms is proportional to eta; after the change of
    frame B -> B - 2 psi(eta) C and the rescaling of the rows it has the limit det(0) of the closed form, with
    det(0) over the row norms 0.54, and the row of the pure power tends to -2 times the tube's period vector. Criteria
    fixed before the run: |det(eta)/det(0) - 1| <= 100 eta (measured 13.4 eta), det(0) over the row norms >= 1e-3. The
    renormalisation is not holomorphic in eta, so none of this tests whether the forms stay a basis (internal review);
    the first version of this test compared the closed form with itself for the pure-power row (internal review)."""
    r = tb.renormalised_local_frame(etas=("1e-3", "1e-4"))
    assert r["det0_over_rows"] >= 1e-3
    for eta, dev in r["deviation"]:
        assert dev <= 100 * float(eta)
    assert all(abs(v + 2) <= 100 * 1e-4 for v in r["fC_over_tube"])   # from the frame at eta = 1e-4 (review: <= 6.2 eta)


def test_power_forms_collapse_at_eta_zero():
    """At eta = 0 the forms z^(p-1) w, z^p w, z^(p+1) w span one class (integration by parts over F_prime, window
    [-N, N]^4, s = -1, t = -17/10, p = 1/7). Window N = 2 (fast): the rank of the relations drops by 2 at eta = 0
    (812 against 814 at eta = 1/5), the forms are dependent, and the relation annihilates the tube's periods exactly
    (registered prediction; held). Window N = 3: two relations, w_-1 = -(400/867) w_1 and w_0 = -(80/17) w_1, the same
    modulo both primes, both annihilating the tube; at eta = 1/5 the 81 forms of [-1, 1]^4 reduce to the three, which are
    independent. Registered predictions that failed: no rank drop at eta = 0 (it is 2 at N = 2 and 3), and the three
    forms a basis at eta = 0."""
    from fractions import Fraction

    pytest = __import__("pytest")
    pytest.importorskip("flint")
    r0 = tb.ibp_window(N=2, eta="0")
    r1 = tb.ibp_window(N=2, eta="1/5")
    assert r1["rank"] - r0["rank"] == 2
    assert r1["basis_independent"] and not r0["basis_independent"]
    assert len(r0["relations"]) == 1 and tb.tube_annihilates(r0["relations"][0]) == 0
    f0 = tb.first_order_forms(t="-17/10")
    f1 = tb.first_order_forms(t="-17/10", eta="1/5")
    tf = tb.torsion_forms()
    r0 = tb.ibp_window(N=3, eta="0", extra=[(2, -2, 2, -2), (-2, 2, -2, 2)],
                       forms={"KzG": f0["KzG"], "omega1": f0["omega1"], **tf})
    r1 = tb.ibp_window(N=3, eta="1/5", forms={**{k: f1[k] for k in ("u-1 - eta v-1", "u0 - eta v0")}, **tf})
    assert r1["rank"] - r0["rank"] == 2
    assert r1["basis_independent"] and r1["inner_reduce_to_basis"] and r1["inner_span"] == 3
    coeffs = sorted(v for rel in r0["relations"] for c, v in rel.items() if c == (0, (-1, 1, -1, 1)))
    assert coeffs == [Fraction(400, 867), Fraction(80, 17)]
    assert all(tb.tube_annihilates(rel) == 0 for rel in r0["relations"])
    # Proposition S's prediction for k = +-2 (fixed before the run): J(n_2) = (t/s)(M_(p+2)/M_(p+1)) J(n_1) = -68/75 J(n_1)
    # and J(n_-2) = (t/s)^-3 (M_(p-2)/M_(p+1)) J(n_1) = 8000/63869 J(n_1), n_k = (-k, k, -k, k).
    assert r0["extra_coordinates"][(-2, 2, -2, 2)] == {(0, (-1, 1, -1, 1)): Fraction(-68, 75)}
    assert r0["extra_coordinates"][(2, -2, 2, -2)] == {(0, (-1, 1, -1, 1)): Fraction(8000, 63869)}
    # Proposition S' (criteria F1, F4 fixed before the runs): u_k = eta v_k with the explicit v_k = K phi_k w, and the
    # first-order relation of the internal review reduced to the exactness of (K + z) gt w at eta = 0.
    assert all(not v for v in r1["form_residues"].values())
    assert not r0["form_residues"]["KzG"] and r0["form_residues"]["omega1"]      # z^(p+1) w does not reduce (control)
    # Proposition J (run 13, criteria fixed before it): the torsion forms sigma_a z^(p+1) w are exact at eta = 1/5 and not
    # at eta = 0 (the run also showed that they span the window's torsion; that jet test is too slow for the suite).
    assert not r1["form_residues"]["tau1"] and not r1["form_residues"]["tau2"]
    assert r0["form_residues"]["tau1"] and r0["form_residues"]["tau2"]


def test_first_order_frame_identity():
    """Proposition S': with Z the vector field dual to dlog z in the stabiliser's frame, (1 + z) Z(log G) = -K,
    K = (s/t)[z2 z4 (z1 + z3)/(z1 z3) - (z2 + z4)], identically (criterion F0, fixed before the run; exact at T = 1/3
    and T = 1/8). Also m = <X(x0), M> is linear in z. Added after the internal review: for every T at once, with
    T = 1/(mu^2 - 1)."""
    for T in ("1/3", "1/8"):
        r = tb.frame_log_G(T)
        assert r["identity"] == 0
        assert sp.Poly(r["m"], *sp.symbols("z1:5")).total_degree() == 1
    assert tb.frame_log_G("mu")["identity"] == 0


def test_stabiliser_makes_the_weight_exact():
    """Proposition S: the conformal Killing fields vanishing at the four corners form a 3-dimensional abelian algebra
    preserving z and d^4x0/prod x0i^2, and d^4x0/prod x0i^2 = P^-1 dlog z ^ dlog u1 ^ dlog u2 ^ dlog u3 with P constant
    (P = 16 i T), so F(z) w = d(P^-1 Fcal(z) dlog u1 ^ dlog u2 ^ dlog u3) off {z = -1} = {w+ w- = 0}. Criteria fixed before
    the run: P constant to 1e-40 at random complex points, |z + 1| <= 1e-40 on {w+ = 0} and {w- = 0} (the first run's
    criterion used z without x13^2/x24^2 and failed at 2/3, recorded; this is the rerun with the cross-ratio). Added
    after the internal review: D+- are the light cones of the two quadruple-cut points, and u3's character is
    constant (determinant -2i in this basis)."""
    for T, P in (("1/3", 16j / 3), ("17/10", 27.2j)):
        r = tb.stabiliser_checks(T=T, points=12)
        assert r["P_spread"] <= 1e-40 and r["z_on_wpm"] <= 1e-40
        assert abs(r["P_first"] - P) < 1e-12
        assert r["quad_cut_points_null"] <= 1e-40 and r["light_cones"] <= 1e-40
    g = tb.stabiliser_generators("1/3")
    assert g["count"] == 3 and g["commute"] and g["preserve_z"] and g["preserve_w"]
    assert g["characters_constant"] and g["characters_det"] == -2 * sp.I


def test_window_pole_bound():
    """The pole bound (GATE_6_PROOF, "The Baikov frame", part 6): the period of every window form has at most a double
    pole at eta = 0. The pinch formula's counts over [-3, 3]^4 equal an internal review's independent count (1195 and
    1206 forms of orders 1 and 2 at level -1, 1365 and 1036 at level 0); its maximum is 2 on [-4, 4]^4 for -2 <= m <= 2.
    Numerically (criterion fixed before the run: slope within 0.01 of the predicted order; measured within about 1e-4 for
    six forms), one form here: the window form z1 z2 z3 z4 z^p w (n = (1, 1, 1, 1), box indices (p, -p, p, -p)) at level 0,
    whose only pinch is of integer type (order 1). The window form z^n has box indices nu0 - n (sign corrected after an
    internal review; the counts are symmetric under n -> -n)."""
    import itertools
    from collections import Counter

    import mpmath as mp

    box = list(itertools.product(range(-3, 4), repeat=4))
    assert Counter(tb.window_pole_order(n, -1) for n in box) == Counter({1: 1195, 2: 1206})
    assert Counter(tb.window_pole_order(n, 0) for n in box) == Counter({1: 1365, 2: 1036})
    assert max(tb.window_pole_order(n, m) for n in itertools.product(range(-4, 5), repeat=4) for m in range(-2, 3)) == 2
    with mp.workdps(25):
        p = mp.mpc("0.13", "0.07")
        nu = (p, -p, p, -p)
        vals = [tb.mb_box_general(nu, 4 + 2 * mp.mpf(e), K=30) for e in ("1e-4", "1e-5")]
        slope = mp.log(abs(vals[1] / vals[0])) / mp.log(10)
    assert abs(slope - tb.window_pole_order((1, 1, 1, 1), 0)) <= 0.01


def test_h3_classes_at_eta_zero():
    """Proposition J: at eta = 0 the closed 3-forms xi_a = iota_(V_a)(z^(p+1) w) of the two scaling generators have
    nonzero periods on the 3-cycles C2, C1 (S^2 x S^1), with the diagonal pairing predicted by Proposition S's frame,
    so H^3 has dimension at least 2 at eta = 0. Criteria fixed before run 14 (30 digits): ratio 1 within 1e-8 and the
    others below 1e-10 relative (held, 15 digits); here numpy with finite differences: 1e-6 and 1e-6. After an internal
    review: the cycles of run 14 (u1 = 9) passed through infinity, which its grid check missed; the parameters are now
    chosen so that a lower bound on |X[5]| is positive, and the periods are unchanged."""
    for p in (1 / 7, 0.13 + 0.07j):
        for cycle in (2, 1):
            r = tb.h3_cycle_periods(cycle=cycle, p=p)
            assert r.pop("X5_lower_bound") > 0.5 and r.pop("X5_min") > 0.5      # the cycle avoids infinity
            main = max(r.values(), key=lambda v: v["predicted_abs"])
            assert abs(abs(main["period"]) / main["predicted_abs"] - 1) < 1e-6
            assert all(abs(v["period"]) < 1e-6 * abs(main["period"]) for v in r.values() if v is not main)


def test_class_identity_in_the_hidden_directions():
    """Part 8: the class identity of condition 2 at the double pole, in the directions v_(p-1), v_p that the power forms
    do not see at eta = 0. R_Sigma(q) = (b_q - c_q b_(p+1))/a_(p+1) from the Mellin-Barnes Laurent coefficients against
    R_T(q) = A(v_q)/A(z^(p+1) w), A = near-end torus + half the two far corner tori. Criterion fixed before run 15:
    relative difference within 1e-3 (measured 1e-9 at two points); here a coarse grid, and the consistency ratios."""
    r = tb.hidden_direction_check(p=0.3, n=6, nxi=12)
    for key in ("q=p-1", "q=p+0"):
        assert r[key]["relative_difference"] < 1e-3
        assert abs(r[key]["tube_consistency"]) < 1e-6 and abs(r[key]["MB_consistency"]) < 1e-10
    ends = r["ends"]
    assert abs(ends["N"]["v_(p-1)"] - ends["F1"]["v_(p-1)"]) > 0.1        # the ends differ for v; only the sum matches


def test_corner_tori_see_the_torsion_at_eta_zero():
    """Part 9: the corner tori are compact twisted cycles at eta = 0. On each, tau_a = sigma_a(corner) z^(p+1) w, so
    tau_1 and tau_2 are not exact at eta = 0; the period matrix on z^(p+1) w, v_(p-1), v_p, tau_1, tau_2 has rank 4,
    its null vector the first-order relation. Criteria fixed before run 17 (1e-6 there, measured 1e-11 and 1e-9); here
    a coarse grid with 1e-5."""
    r = tb.corner_torus_period_matrix(p=0.3, n=6, nxi=12)
    pred = {"N": (0, -1), "F1": (1, 0), "F2": (1, 0), "gN": (0, 1), "gF1": (-1, 0), "gF2": (-1, 0)}
    for k, (a, b) in r["sigma"].items():
        assert abs(a - pred[k][0]) < 1e-5 and abs(b - pred[k][1]) < 1e-5
    sv = r["singular_values"]
    assert sv[3] > 1e-3 and sv[4] < 1e-5 and r["null_vector_error"] < 1e-5
    assert min(abs(v) for v in r["z^(p+1)_periods"].values()) > 0.1     # nonzero: the tau periods are not zero


def test_third_direction_at_the_double_pole():
    """Part 10: Phi0 = z1 z2 z^p w spans, with z^(p+1) w, v_p and the torsion, the window's classes at eta = 0, and both
    double-pole functionals vanish on it (the pole bound; the corner values), while z^p w gives c_0 on the tube side.
    Criteria fixed before run 19 (there 1e-6, measured 1e-11; Mellin-Barnes side there, 1e-15); here a coarse grid, the
    window N = 3 and no Mellin-Barnes fit."""
    r = tb.third_direction_check(p=0.3, n=6, nxi=12, mb=False)
    assert r["window"] == {"rank_five": 4, "rank_with_Phi0": 5, "rank_random_eta": 3}
    assert abs(r["tubes"]["z^p"] / r["c_0"] - 1) < 1e-5
    assert abs(r["tubes"]["Phi0"]) < 1e-6 and r["tubes"]["Phi0_single_torus_max"] < 1e-6
    # Part 12 (run 23): every corner torus annihilates (K+z) g~ w, by the residue mechanism (1e-11 on the fine grid).
    assert r["tubes"]["Kg_single_torus_max"] < 1e-6
    assert abs(r["tubes"]["K_near"] - 1) < 1e-6 and abs(r["tubes"]["K_far"] - 0.3 / 1.3) < 1e-6

def test_window_box_parity_sign():
    """Part 10, run 20: Mellin-Barnes boxes represent window forms with the sign (-1)^|n|. At p = 0.3, s = -1 the exact
    window coordinates force D(z1 z^p w)/D(z^(p+1) w) = s c_0/4 = 13/12 (review 16); here from one eta = 1e-4 (error
    O(eta)) at t = -1/5. Without the sign the ratio would be -13/12."""
    with mp.workdps(25):
        eta, S, T = mp.mpf("1e-4"), mp.mpf(1), mp.mpf("0.2")
        z1 = tb.window_box((1, 0, 0, 0), eta, "0.3", S, T, K=30)
        w1 = 5 * tb.window_box((-1, 1, -1, 1), eta, "0.3", S, T, K=30)
        assert abs(z1 / w1 / (mp.mpf(13) / 12) - 1) < 1e-3


def test_infinity_vanishing_data():
    """Part 11, Proposition K: the exact data at infinity (run 21, criteria fixed before it), for symbolic s, t. G_2
    has rank 3 with kernel P = (1,1,1,1), Gbar is smooth and tangent to infinity only at P, the conics at infinity are
    smooth, the opposite lines meet G_2 in simple roots, the adjacent lines in one double root where both plane
    derivatives are nonzero, and chi(U_B) = 3 by inclusion-exclusion."""
    s, t = sp.symbols("s t")
    d = tb.infinity_vanishing_data()

    def harmless(expr):  # a nonzero constant times powers of s, t, s + t: nonzero whenever s t (s + t) != 0
        c, factors = sp.factor_list(sp.expand(expr))
        return c != 0 and all(sp.expand(b ** 2) in {s ** 2, t ** 2, sp.expand((s + t) ** 2)} for b, _ in factors)

    assert d["rank_G2"] == 3 and d["kernel_is_P"]
    assert sp.simplify(d["G1_at_P"] + s * t * (s + t) / 4) == 0
    assert sp.simplify(d["det_Gbar"] - s ** 4 * t ** 4 * (s + t) ** 4 / 65536) == 0
    assert all(sp.simplify(c + s ** 2 * t ** 2 * (s + t) ** 2 / 1024) == 0 for c in d["conic_dets"])
    for pair, e in d["lines"].items():
        assert all(harmless(c) for c in e["end_coefficients"])
        if pair in ((1, 3), (2, 4)):
            assert harmless(e["discriminant"])
        else:
            assert e["discriminant"] == 0 and e["plane_rank"] == 1
            assert all(harmless(c) for c in e["double_root"]) and all(harmless(c) for c in e["derivatives"])
    assert sp.expand(16 * d["lines"][(1, 2)]["plane_form"] - (s * t * sp.Symbol("Z0") - t * sp.Symbol("Z3")
                                                              - s * sp.Symbol("Z4")) ** 2) == 0
    assert all(harmless(v) for v in d["corner_values"])
    assert harmless(d["G1_at_P"]) and harmless(d["det_Gbar"]) and all(harmless(c) for c in d["conic_dets"])
    assert d["chi"] == 3
    assert d["chi_strata"][()] == 1 and d["chi_strata"][(1, 3)] == 0 and d["chi_strata"][(1, 2, 3, 4)] == 0



def test_hard_region_cycle():
    """Part 13 (run 25, criteria fixed before it): the analytic part of each period at t = 0 (after a common factor)
    is sigma_A times the period of one holomorphic family of compact cycles, and its eta^-1 coefficient l is a
    functional on H^4 at eta = 0 that sees, among the window's five classes, only Phi0. The closed form: 0 for
    |n| <= 1, -1 (times pi^2) for |n| = 2, invariant under g and the reflections; zero on (K+z) g~ w. The test that
    could fail (run 25: 91 of 91 forms at three points, both primes): the Phi0-coordinate of each window form's
    reduction equals l(F)/l(Phi0); here one point and one prime. The closed form is the Mellin-Barnes residue sum
    (run 25, H2: 1e-9 or better; here 1e-8)."""
    import itertools

    ell = tb.hard_region_functional
    for n in itertools.product((-1, 0, 1), repeat=4):
        if sum(n) <= 1:
            assert ell(n, "3/10", 1, "17/10") == 0
        elif sum(n) == 2:
            assert ell(n, "3/10", 1, "17/10") == -1
    for n in ((1, 1, 1, 0), (1, 1, 1, 1), (2, 1, 0, 0), (3, 0, 0, 0)):
        v = ell(n, "2/9", 1, "29/10")
        assert v == ell((n[2], n[3], n[0], n[1]), "2/9", 1, "29/10") == ell((n[2], n[1], n[0], n[3]), "2/9", 1, "29/10")
    kzg = tb.first_order_forms(p="3/10", s="-1", t="-17/10")["KzG"]
    assert all(sum(m) <= 1 for m in kzg) and sum(c * ell(m, "3/10", 1, "17/10") for m, c in kzg.items()) == 0
    r = tb.hard_region_check(p="1/7", t="-1/3")
    assert r["agree"] == 91 and r["mismatch"] == [] and r["not_reducible"] == [(2, 1, 1, 1), (2, 2, 0, 0)]
    assert r["l_on_classes"]["Phi0"] == -1 and all(v == 0 for k, v in r["l_on_classes"].items() if k != "Phi0")
    with mp.workdps(25):
        e1, e2 = mp.mpf("1e-6"), mp.mpf("2e-6")
        a1 = e1 * tb.hard_region_part((1, 1, 0, 0), e1, "0.3", 1, "0.4", K=15)[0]
        a2 = e2 * tb.hard_region_part((1, 1, 0, 0), e2, "0.3", 1, "0.4", K=15)[0]
        assert abs((2 * a1 - a2) / (-mp.pi ** 2) - 1) < 1e-8


def test_half_integer_concentration():
    """Part 14 (run 26, criteria fixed before it): for eta in 1/2 + Z and p not in Z the cohomology is concentrated in
    degree 4 with dimension 3 (Proposition K'). The exact data of the proof: the corners (two planes and a homogeneous
    quadratic cone tangent to both), the edges, the opposite conics, chi(Y) = 0 and chi(H_Y) = 3. The tests that could
    fail, over finite fields (Grothendieck-Lefschetz; run 26: 137 cases at r = 1 and a grid up to F_(3^6), F_(5^4)):
    the character sum over Y vanishes, and the reciprocal L-function of the cone at infinity H_Y is a cubic whose
    reciprocal roots have absolute value ell (weight 2). U_B gives the same sums as H_Y (an identity given the first;
    it checks the code). Control: with the resonant exponents (1,1,1,1)/4 the sum over Y does not vanish."""
    from fractions import Fraction as Fr

    X = sp.Symbol("X")

    def zero(h, N):
        return sp.Poly(sum(c * X ** k for k, c in enumerate(h)), X).rem(sp.Poly(sp.cyclotomic_poly(N, X), X)).is_zero

    assert tb.half_integer_data()["ok"]
    for ell, N, a, (s, t) in ((7, 3, 1, (1, 1)), (13, 4, 1, (Fr(-1), Fr(-17, 10))), (11, 5, 2, (1, 1)), (13, 6, 1, (1, 1))):
        assert zero(tb.character_sum("Y", ell, 1, s, t, (-a, a, -a, a), N), N)
    assert zero(tb.character_sum("Y", 3, 2, 1, 1, (1, 1, 1, 1), 2), 2)
    hs = [tb.character_sum("H_Y", 3, r, 1, 1, (1, 1, 1, 1), 2) for r in range(1, 7)]
    P = tb.reciprocal_l_function(hs, 2)
    assert all(P[k].is_zero for k in (4, 5, 6)) and not P[3].is_zero
    assert all(abs(w - 1) < 1e-9 for w in tb.l_function_weights(P, 2, 3))
    for r in (1, 2):
        hu = tb.character_sum("U_B", 3, r, 1, 1, (1, 1, 1, 1), 2)
        assert zero([u - v for u, v in zip(hu, hs[r - 1])], 2)
    assert not zero(tb.character_sum("Y", 5, 1, 1, 2, (1, 1, 1, 1), 4), 4)


def test_integer_eta_structure():
    """Part 15 (run 27, criteria fixed before it): the exact data for the double cover at eta = 0, and the
    finite-field form S_r = (eps q^3)^r - sum_3 (d q^2)^r + sum_5 (g q)^r, recovered uniquely at ell = 3 (p = 1/2,
    r <= 4) and ell = 5 (p = 1/4, r <= 3). Control: changing one count by 1 leaves no fit."""
    from fractions import Fraction as Fr
    assert tb.integer_eta_data()["ok"]
    hs = [tb.character_sum("U_B", 3, r, Fr(1), Fr(1), (1, 1, 1, 1), 2, 1, method="table") for r in (1, 2, 3, 4)]
    assert tb.integer_eta_fit(hs, 3, 2) == [(2, (2, 2, 2), (0, 2, 2, 2, 2))]
    hs = [tb.character_sum("U_B", 5, r, Fr(1), Fr(2), (3, 1, 3, 1), 4, 2, method="table") for r in (1, 2, 3)]
    assert tb.integer_eta_fit(hs, 5, 4) == [(6, (6, 6, 6), (0, 6, 6, 6, 6))]
    hs[2] = [hs[2][0] + 1] + list(hs[2][1:])
    assert tb.integer_eta_fit(hs, 5, 4) == []
