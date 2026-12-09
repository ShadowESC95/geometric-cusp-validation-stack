"""From the contour to the keyhole chain as a homology (GATE_6_GLOBAL section 7, Proposition H)."""
import numpy as np
import pytest

from geocusp import contour_homology as ch
from geocusp import cusp_local as cl
from geocusp import feynman_contour as fc


def test_null_field_and_straight_homotopy_on_the_cones():
    """Spacelike diagonals: on random points of the four cones, out to the far zone, the null field
    W = h p1 exists (the zeros needing opposite signs are never interleaved), is strictly admissible
    (h a_i < 0), and along U_t = (1 - t) sigma V + t W the imaginary part at the zero of the real part
    stays negative, the zero moving by far less than half the gap."""
    out = ch.survey(fc.Contour(region="--"), n=40, seed=1)
    assert out["inconsistent"] == 0 and out["points"] == 160
    assert out["min_admissibility"] > 0 and out["min_margin"] > 0
    assert out["max_shift_over_half_gap"] < 1e-3


def test_homotopy_near_the_edges():
    """Within 1e-3 of an edge the margin is small only at t = 0, the contour itself; for t >= 0.1 it is
    at least about t, since Im <= t h a_i there, away from the balls of radius 2 delta1 around the cusps
    (inside them the amplitude of h varies along the move, and only the sign is claimed)."""
    C = fc.Contour(region="--")
    rng = np.random.default_rng(4)
    count = 0
    for _ in range(80):
        j = rng.integers(4)
        base = C.x[j] + rng.uniform(0.05, 0.95) * (C.x[(j + 1) % 4] - C.x[j])
        x0 = base + 10 ** rng.uniform(-5, -3) * rng.normal(size=4)
        X, a, s, need = ch.line_zeros(C, x0)
        for i in range(4):
            if np.isfinite(s[i]) and abs(s[i]) < 0.1:
                x = x0 + s[i] * C.p[0]
                m = ch.homotopy_margin(C, x, i, ts=np.linspace(0.1, 1.0, 10))
                assert m["consistent"] and m["margin"] > 0 and m["shift_over_half_gap"] < 1e-3
                if min(np.linalg.norm(x - xc) for xc in C.x) > 2 * ch.DELTA1:
                    assert m["margin"] > 0.09
                    count += 1
    assert count > 40


@pytest.mark.parametrize("beta, rho, kappa", [(0.3, 0.2, 0.1), (0.7, 0.05, -0.15), (-0.5, 0.3, 0.2), (1.4, 0.2, 0.1)])
def test_alpha_only_slice_is_the_keyhole(beta, rho, kappa):
    """Step 3: at fixed (beta, rho, kappa) the alpha-only contour gives the limit of the real line with
    -i eps, which is the sum of keyholes (zero outside -T < beta < 1)."""
    f = lambda L: np.exp(0.2 * L)
    A = ch.alpha_only_slice(f, beta, rho, kappa)
    k1, k2 = (cl.general_keyhole_sum(f, beta, rho, kappa, -1.0, -1.7, e)[0] for e in (1e-7, 2e-7))
    key = 2 * k1 - k2                                  # linear in eps: extrapolated to eps = 0
    assert abs(A - key) < 1e-6 * max(abs(key), 1.0)
    assert abs(A.real) < 1e-9 * max(abs(A), 1.0)


@pytest.mark.parametrize("beta", [0.1, 0.3, 0.6, 0.9])
def test_timelike_pinch_on_rho_equal_beta_one_minus_beta(beta):
    """With s = 1, t = -0.45 the zeros of x01^2 and x03^2 need opposite signs of h and coincide exactly on
    rho = beta (1 - beta), for beta below and above T: no null field is admissible there. Off the
    surface their distance grows linearly in rho - beta (1 - beta)."""
    rho = beta * (1 - beta)
    zeros, coeff, const = cl.general_alpha_zeros(beta, rho, 0.1, 1.0, -0.45, 0.0)
    assert np.sign(coeff["u1"]) != np.sign(coeff["u3"])
    assert abs(zeros["u1"] - zeros["u3"]) < 1e-12
    gaps = [abs(cl.general_alpha_zeros(beta, rho + d, 0.1, 1.0, -0.45, 0.0)[0]["u1"]
                - cl.general_alpha_zeros(beta, rho + d, 0.1, 1.0, -0.45, 0.0)[0]["u3"]) for d in (1e-3, 2e-3)]
    assert abs(gaps[1] / gaps[0] - 2) < 1e-9


def test_null_field_vanishes_linearly_at_the_closing_edges_and_jumps_on_L12():
    """At the zeros of the cone of x_3 near the edges (2,3) and (3,4), |h a_3| tends to 0 linearly with the
    gap (the field vanishes where the zeros pinch); next to the edge (1,2), where a_1 = a_2 = 0, h tends
    to +h0 and -h0 from the two sides of beta = 0, so W is discontinuous on L12."""
    C = fc.Contour(region="--")
    p1 = C.p[0]
    for j in (1, 2):                                    # the edges (2,3) and (3,4): x[j] to x[j+1]
        base = C.x[j] + 0.4 * (C.x[j + 1] - C.x[j])
        e = np.array([0.0, 0.3, -0.5, 0.8])
        vals = []
        for d in (1e-3, 1e-4):
            x0 = base + d * e
            X, a, s, need = ch.line_zeros(C, x0)
            i = 2                                        # the cone of x_3
            x = x0 + s[i] * p1
            h, gap, ok = ch.null_field(C, x, h0=1e-6, width=0.05)
            assert ok and h * a[i] < 0
            vals.append((abs(h), gap))
        assert vals[1][0] < 0.2 * vals[0][0] and vals[1][1] < 0.2 * vals[0][1]
    from geocusp import lorentzian_edges as le

    pm, pp = C.p[0], C.p[1]                              # near the interior of (1,2), beta = +-1e-6
    e1, e2 = le._transverse_basis(pm, pp)
    mid = C.x[0] + 0.5 * pm
    side = []
    for sgn in (1, -1):
        x = mid + sgn * 1e-6 * pp + 1e-4 * e1
        side.append(ch.null_field(C, x, h0=1e-6, width=0.05)[0])
    assert side[0] * side[1] < 0 and min(abs(side[0]), abs(side[1])) > 1e-7


def test_end_chain_lies_on_the_cone_along_L3():
    """x_3 + C p1 is inside the cone of x_3: at t = 1 the null field leaves points of L3 on that cone, so the
    end chain touches the cones along L12, L3, L4 (a relative face of the homology, of period zero)."""
    C = fc.Contour(region="--")
    p1 = C.p[0]
    for lam in (0.7, -2.0, 3.1):
        x = C.x[2] + lam * p1
        h = ch.null_field(C, x)[0]
        z = x + 1j * h * p1 - C.x[2]
        assert abs(fc.mdot(z, z)) < 1e-15


def test_wrong_side_bound():
    """Lemma H1: where h a_i > 0 the sign change of h lies between x and the zero of x0i^2 on its p1-line, so
    |h a_i| <= (h0/w) |x0i^2| and |a_i| gap <= 2 |x0i^2|: the factor 1/|a_i| cancels near a_i = 0."""
    out = ch.wrong_side_check(fc.Contour(region="--"), n=3000, seed=2)
    assert out["pairs"] > 1000 and out["violations"] == 0


def test_margin_near_lines_edges_and_cusps():
    """Lemma H2: the margin (h0/w) K_i <= -sigma V.(x - x_i) on points of each cone near the null lines
    through the cusps along p1, near the edges, near the cusps and out to the far zone (float64 scales)."""
    out = ch.margin_survey(fc.Contour(region="--"), n=60, seed=1)
    assert len(out) == 16
    assert sum(v["inadmissible"] for v in out.values()) == 0
    assert max(v["max_ratio"] for v in out.values()) < 1e-2
    assert sum(v["wrong_side"] for v in out.values()) > 20


def test_zero_near_x3_without_the_cusp_cutoff():
    """At 80 digits: with the null field of full size up to the cusp, the straight homotopy has a genuine zero
    of x03^2 at about 1e-12 from x3 along L3 (the earlier form of Proposition H); with the amplitude cut off
    near the cusps the same fixed point stops without a zero (h changes sign), and on the real-part zero set,
    which is the real check, Im < 0 there."""
    C = fc.Contour(region="--")
    bad = ch.cusp_line_probe(C, lam="1e-12", t="0.5", delta1=None)
    assert bad["found"] and bad["wrong_side"] and bad["relative"] < 1e-30
    good = ch.cusp_line_probe(C, lam="1e-12", t="0.5", delta1=0.02)
    assert not good["found"]
    scan = ch.cusp_line_scan(C, 2, 2, ["1e-12", "3e-12"], ["1e-24", "1e-22", "1e-20"], ["0.5"], delta1=0.02,
                             phis=("0.7",))
    assert scan["points"] > 0 and scan["max_im_over_scale"] < 0


def test_margin_constants_and_cutoff_condition():
    """The constant E of Lemma H2 (frames of x1, x2 contain p1, so their B1 vanishes), and the condition on the
    cutoff radius: delta1 > max(4, 96 C1/min|D|) h0^2 |p1|/w (Lemma H2 needs half; the factor 2 is used at
    eps = 0)."""
    C = fc.Contour(region="--")
    k = ch.margin_constants(C)
    assert k["B1"][0] < 1e-12 and k["B1"][1] < 1e-12 and min(k["B1"][2:]) > 0.5
    assert 1e-14 < k["E"] < 1e-12
    D = min(abs(2 * fc.mdot(C.p[j - 1], C.p[j])) for j in range(4))
    need = max(4.0, 96 * k["C1"] / D) * 1e-12 * np.linalg.norm(C.p[0]) / 0.05
    assert need < 1e-8 < ch.DELTA1


def test_timelike_rotation_separates_the_pinch():
    """Timelike (s = 1, t = -T): rotating the transverse plane, y -> (1 + i nu) y, gives x02^2, x01^2, x03^2 the
    Feynman sign (Im C = -2 nu rho) and on the pinch sphere rho = beta (1 - beta) separates the zeros of
    x01^2 and x03^2 by nu (2 i - nu), in the order the contour needs; a null field is then needed only for
    x04^2. Near the sphere, away from the edges, the slope it needs is small."""
    rng = np.random.default_rng(5)
    T, nu = 0.45, 0.05
    worst = 0.0
    for _ in range(400):
        beta = rng.uniform(0.1, 0.9)
        theta = rng.uniform(0, 2 * np.pi)
        r = np.sqrt(beta * (1 - beta))
        d = ch.timelike_rotated_zeros(beta, r, theta, T, nu)
        assert abs((d["u1"]["zero"] - d["u3"]["zero"]) - nu * (2j - nu)) < 1e-12
        for k in ("w", "u1", "u3"):
            assert abs(d[k]["C"].imag + 2 * nu * r * r) < 1e-12 and d[k]["m"] > 0
        assert d["u1"]["sigma"] != d["u3"]["sigma"]
        if abs(np.cos(theta)) < 0.9:                       # away from the plane of the edges (3,4), (4,1)
            worst = max(worst, ch.timelike_required_slope(beta, r * (1 + 0.01 * rng.uniform(-1, 1)), theta, T, nu))
    assert worst < 1.0


def test_timelike_rotation_must_vanish_at_the_closing_chords():
    """Near the chord of the edge (3,4), a constant rotation makes the real parts of the zeros of x03^2 and x04^2
    coincide with their imaginary parts in the wrong order (a deficit > 0): no contour alpha + i h(alpha)
    separates them. With the rotation switched off quadratically at the chords the slope stays small."""
    from scipy.optimize import brentq

    T, beta = 0.727, 0.8
    r0 = np.sqrt(T / (1 - T)) * (1 - beta)
    phi = 2.09                                          # a direction in the normal plane of the chord

    def point(s):
        return r0 + s * np.cos(phi), s * np.sin(phi) / r0

    def dre(s, nu):
        r, th = point(s)
        d = ch.timelike_rotated_zeros(beta, r, th, T, nu)
        return d["u4"]["r"] - d["u3"]["r"]

    s = brentq(lambda u: dre(u, 0.05), 0.005, 0.03, xtol=1e-14)
    r, th = point(s)
    d = ch.timelike_rotated_zeros(beta, r, th, T, 0.05)
    assert -(d["u3"]["m"] + d["u4"]["m"]) > 1e-3
    worst = 0.0
    for u in np.linspace(1e-5, 0.05, 400):
        r, th = point(u)
        nu = ch.timelike_rotation(beta, r, th, T)
        worst = max(worst, ch.timelike_required_slope(beta, r, th, T, nu))
    assert worst < 0.1


def test_lower_bound_of_lemma_H2_outside_the_strips():
    """Away from the strips and the balls around the cusps, B >= 1.2e-24 (proved with the certificate's
    constants; (M'') needs E h0^2 = 1.2e-25). Sampled near the strip boundaries, where B is smallest."""
    C = fc.Contour(region="--")
    out = ch.lower_bound_outside_strips(C, n=3000, seed=2)
    assert out["points"] > 1000 and out["min_B"] > 1.2e-24
    small = ch.small_B_points_in_strips(C, n=6000, seed=2)    # the contrapositive, where the proof bites
    assert small["B_below_B_star"] > 10 and small["outside_strips"] == 0


def test_timelike_homotopy_near_the_pinch_sphere():
    """Timelike, in four dimensions: with the rotation of the transverse plane (switched off at the closing chords),
    the straight homotopy from the contour to the end chain has no zero on the wrong side at points of the
    cones near the pinch sphere. (Near the special base points the simple fields tried fail; see
    GATE_6_GLOBAL.)"""
    out = ch.timelike_homotopy_survey("sphere", n=20, seed=3)
    assert out["converged"] > 60 and out["wrong_sign"] == 0


def test_timelike_envelope_near_the_special_base_points():
    """With the McShane envelope of the slice conditions as null field (admissible by construction) and the cusp
    cutoff, the four-dimensional homotopy has no zero on the wrong side near the special base points, where the
    simple bump fields fail."""
    out = ch.timelike_homotopy_survey("special", n=20, seed=4, variant="envelope", cusp_cutoff=0.02)
    assert out["converged"] > 60 and out["wrong_sign"] == 0


def test_end_chain_near_the_cusps_loses_only_on_its_own_cone():
    """Lemma H4 near x3: on the two adjacent cones the end chain dominates the contour with ratio about 1; on the
    cusp's own cone the ratio falls linearly with the distance d (the cutoff and a_3 ~ d), a loss that costs only a
    logarithm after the integration across the cone."""
    out = ch.cusp_domination(fc.Contour(region="--"), 2, ds=(1e-4, 1e-5), n=400, seed=3)
    assert out[1e-4]["adjacent_min"] > 0.5 and out[1e-5]["adjacent_min"] > 0.5
    r = out[1e-4]["own_q05"] / out[1e-5]["own_q05"]
    assert 3 < r < 30                                    # about a factor 10 per decade of d


def test_timelike_cusp_cutoff_is_needed():
    """At 60 digits near x3 (timelike square): without the cusp cutoff the envelope field stays at full size next to
    the cusp and the displaced x03^2 has a positive imaginary part on the zero set of its real part (a zero nearby);
    with the cutoff it is negative there."""
    bad = ch.timelike_cusp_scan(2, 2, ["-1e-12"], ["-1e-25"], ["0.8"], cusp_cutoff=None, phis=("0.7", "2.2"))
    good = ch.timelike_cusp_scan(2, 2, ["-1e-12"], ["-1e-25"], ["0.8"], cusp_cutoff=0.02, phis=("0.7", "2.2"))
    assert bad["points"] > 0 and bad["max_im_over_scale"] > 0
    assert good["points"] > 0 and good["max_im_over_scale"] < 0


def test_lemma_H4_local_bounds_at_the_cusps():
    """The three local lower bounds of Lemma H4 near the cusps hold with constants well above those of the proof
    (1/(16 sqrt 2) for the own cone, 6e-6 to 1.6e-5 for the adjacent cones, of order (h0/delta1) d for the partner)."""
    out = ch.h4_local_bounds(fc.Contour(region="--"), ds=(1e-3, 1e-5), n=300, seed=5)
    assert len(out) == 10
    for (cusp, kind), r in out.items():
        assert r > {"own": 1 / (16 * np.sqrt(2)), "adjacent": 2e-4, "edge (1,2) partner": 0.5}[kind], (cusp, kind, r)


def test_timelike_reduction_conditions():
    """The timelike reduction lemma needs b_i > 0, tau_eff > 0 and L_h Kbar < 2 b_i + |a_i| tau_eff at points of the
    cones; all three hold on the sampled points in every family (pinch sphere, chords, special base points, cusps,
    generic). Not sampled: next to the null hyperplane through x3, where the envelope as defined diverges and the
    third condition fails."""
    out = ch.timelike_margin_survey(n=150, seed=4)
    for name, r in out.items():
        assert r["points"] > 300 and r["b_not_positive"] == 0, (name, r)
        assert r["max_MT_ratio"] < 0.1 and r["min_tau_eff_ratio"] > 0, (name, r)


def test_timelike_end_chain_strict_where_the_rotation_separates():
    """On the surface rho = beta (1 - beta)/(1 - nu^2) near the pinch sphere the real parts of the rotated zeros of
    x01^2 and x03^2 coincide. A strictness h0 tanh(gap/w) alone would vanish there and the end chain would touch the
    polar divisor; with half the rotation margin added, its imaginary part at each zero, E_i = -|a_i| (m_i + sigma_i
    h(r_i)), is at most -|a_i| m_i / 2 < 0."""
    T, nu = 0.45, 1e-6
    for beta in (0.3, 0.6):
        rho = beta * (1 - beta) / (1 - nu ** 2)
        h, d = ch.timelike_slice_envelope(beta, np.sqrt(rho), 2.0, T, nu)
        assert abs(d["u1"]["r"] - d["u3"]["r"]) < 1e-12 and d["u1"]["m"] > 0 and d["u3"]["m"] > 0
        for k in d:
            z = d[k]
            E = -abs(z["a"]) * (z["m"] + z["sigma"] * h(z["r"]))
            assert E <= -abs(z["a"]) * max(z["m"], 0) / 2 * (1 - 1e-9) and E < 0, (k, E)


def test_uniform_bound_along_the_homotopy():
    """Lemma H5: along the spacelike homotopy each invariant stays at least a fixed fraction of the smaller of its
    values at the two ends (the proof gives a constant of order h0/w; numerically the ratio is 1)."""
    out = ch.homotopy_uniform_bound(fc.Contour(region="--"), n=120, seed=2, ts=np.linspace(0, 1, 21))
    for name, r in out.items():
        assert r["points"] > 80 and r["min_ratio"] > 1e-5, (name, r)


def test_uniform_bound_along_the_shrink():
    """Lemma H5': along the shrink x + i lam V, sigma <= lam <= 1, each invariant stays at least a quarter of its
    value on the shrunk contour, and the proof's hypothesis |V^2| <= b holds where |X| < 2|V^2|; both from the
    inner zone to radius 1e4 (numerically the ratio is 1)."""
    out = ch.shrink_uniform_bound(fc.Contour(region="--"), radii=(0.5, 5, 1e4), n=60, seed=3, n_lam=120)
    for R, r in out.items():
        assert r["points"] > 30 and r["min_ratio"] >= 0.25, (R, r)
        assert r["max_V2_over_b_on_cancellation"] <= 1.0, (R, r)


def test_uniform_mass_removes_the_chord_coincidences():
    """With a uniform mass the chord coincidences are lifted by M^2: a constant rotation below
    nu* = sqrt(M^2 (1 - nu^2)/(T(1-T))) leaves no wrong-order coincidence and a bounded slope, also at the special
    base points; above it, or without the mass, they come back (predictions fixed before the first run)."""
    T = 0.727
    assert ch.timelike_chord_coincidences(T, 0.05, 0.0, rays=24, steps=300) > 0
    assert ch.timelike_chord_coincidences(T, 0.05, 1e-3, rays=24, steps=300) == 0
    assert ch.timelike_chord_coincidences(T, 0.1, 1e-3, rays=24, steps=300) > 0
    rng = np.random.default_rng(4)
    worst = 0.0
    for _ in range(3000):
        b0, r0 = [(T, np.sqrt(T * (1 - T))), (1.0, 0.0), (0.0, 0.0)][rng.integers(3)]
        e = 10 ** rng.uniform(-6, -1)
        beta = float(np.clip(b0 + e * rng.normal(), 1e-4, 1 - 1e-4))
        worst = max(worst, ch.timelike_required_slope(beta, abs(r0 + e * rng.normal()), e * rng.normal(), T, 0.05, 1e-3))
    assert worst < 20


def test_time_margin_next_to_L12():
    """Lemma H5'': |x0J^2(x + i U_t)| >= (h0/w) max(|X_J|, 2(1-t) b_J). Next to L12 beyond x2 (the own cone and
    the (1,2) partner) the first run found the smallest ratio to max(|X_J|, (1-t) b_J) equal to 1 on 7872
    points; here a subset, against the lemma's constant h0/w."""
    C = fc.Contour(region="--")
    assert ch.time_margin_ratio(C, cusp=1, deltas=(1e-2,)) >= 1e-6 / 0.05


def test_keyhole_slice_is_dominated_by_the_end_chain():
    """Lemma S': slice by slice the keyhole's integral of |Omega| is at most C times that of the end chain's
    majorant (here F = 1, so the two agree). The pre-registered criterion of the first run (C = 10) held on 620
    lines (about 333 with a keyhole), largest ratio 0.27; here lines through random points and next to the edges."""
    C = fc.Contour(region="--")
    rng = np.random.default_rng(5)
    pts = [rng.uniform(-3, 3, 4) for _ in range(4)]
    for j in range(4):
        v = rng.normal(size=4)
        pts.append(C.x[j] + 0.5 * C.p[j] + 1e-4 * v / np.linalg.norm(v))
    ratios = [ch.keyhole_slice_ratio(C, x) for x in pts]
    ratios = [r for r in ratios if np.isfinite(r)]
    assert len(ratios) >= 6 and max(ratios) <= 10
