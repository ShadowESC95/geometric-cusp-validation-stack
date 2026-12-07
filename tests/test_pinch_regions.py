"""The collinear pinch in the twistor chart and the weights of its blow-up (exact)."""
import sympy as sp

from geocusp import pinch_regions as pr


def test_pinch_locus_is_the_two_null_lines_through_the_cusp():
    a, b, c, d = sp.symbols("a b c d")
    out = {(n1, n2): sols for n1, n2, sols in pr.pinch_locus()}
    assert out[("a", "d")] == []
    assert out[("d", "ad-bc")] == [{b: 0, c: 0, d: 0}]
    assert out[("a", "ad-bc")] == [{a: 0, b: 0, c: 0}]


def test_weights_of_the_blow_up():
    r = pr.fan_report()
    assert r["112_alone_orbifold_index_2"]
    assert r["symmetric_fan_smooth_and_nc"]
    assert r["log_poles_on_the_half_space_rays"]
    assert r["real_structure_fixes_only_112"]


def test_pole_order_on_the_half_space():
    """Off the tie plane but in the half-space w_d >= w_b + w_c the divisor still carries a log pole, with z = oo on it."""
    r = pr.analyse_cone(((1, 0, 2), (0, 1, 0), (0, 0, 1)))
    assert r["index"] == 1 and r["orders"][0] == 1


def test_cusp_corner_resolution():
    """The cusp corner in four variables: inserting the rays fixed by the real structure first gives a smooth fan,
    symmetric under b <-> c, refining the tie hyperplane, with the strict transform of ad - bc resolved in every chart,
    log poles exactly on the half-space w_a + w_d >= w_b + w_c, and z a coordinate on seven tie rays including the soft
    ray (1,1,1,1) and the two edges' rays. Inserting the mirror pairs first (the order set before the first run)
    gives the same rays but a fan that is not symmetric."""
    r = pr.cusp_fan_report()
    assert r["smooth"] and r["refines_tie_hyperplane"] and r["strict_transform_resolved"]
    assert r["log_pole_exactly_on_half_space"] and r["symmetric"] and r["cones"] == 20
    assert {(1, 1, 1, 1), (0, 1, 1, 2), (2, 1, 1, 0)} <= set(r["z_coordinate_rays"]) and len(r["z_coordinate_rays"]) == 7
    assert not pr.cusp_fan_report(pr.CUSP_RAYS_PAIRS_FIRST)["symmetric"]


def test_null_line_blowups():
    """Expectations fixed before the run: along L3 and L4 only x03^2, resp. x04^2, has weight 2 and the form vanishes
    to first order on the exceptional divisor (pole order -1, not a polar divisor), with the zero alpha_3 = |v|^2/u,
    alpha_4 = T - |v|^2/u continuous where u != 0; along L12 (the extended edge (1,2)) x01^2 and x02^2 both have weight
    2, the divisor carries a log pole and z has weight 0 (a coordinate on it)."""
    r = pr.null_line_blowups()
    assert r["L3"]["weights"] == {"x01": 0, "x02": 0, "x03": 2, "x04": 0} and r["L3"]["pole_order"] == -1
    assert r["L4"]["weights"] == {"x01": 0, "x02": 0, "x03": 0, "x04": 2} and r["L4"]["pole_order"] == -1
    assert r["L12"]["weights"] == {"x01": 2, "x02": 2, "x03": 0, "x04": 0} and r["L12"]["pole_order"] == 1
    assert r["L12"]["z_weight"] == 0 and r["L3"]["z_weight"] == -2 and r["L4"]["z_weight"] == 2


def test_line_junctions():
    """L3 and L4 lie in their own cones (ad - bc = 0) and enter their cusps along the soft ray with all four chart
    coordinates vanishing simply; L12 is the strict line a = b = c = 0 of the edge (1,2). A first check with a flat
    tolerance 1e-10 failed at lam = 1e-6 because the chart solve near a cusp loses precision like 1/lam (measured
    deviations are 0.36 eps/lam over eight decades); this test bounds the deviations by 100 eps/lam, the round-off
    level, and the identities themselves are exact (x03^2 = 0 identically on L3, x04^2 on L4)."""
    r = pr.line_junctions()
    for k in ("L3", "L4"):
        assert r[k]["quadric_deviation_over_eps_per_lam"] < 100 and r[k]["constant_spread_over_eps_per_lam"] < 100
        assert min(abs(v) for v in r[k]["direction"]) > 0.1
    assert r["L12"]["abc_over_d"] < 1e-12


def test_octahedral_resolution_is_one_global_space():
    """Ledger item 2. Blowing up G(2,4) along the strata of the octahedral configuration (six fixed points, twelve lines,
    the (1,1,2) step on every line, eight planes) needs no chart choices once the order of the steps is fixed, and
    resolves all six Plucker divisors. Criteria fixed
    before the run: in the chart at x2, ordinary blow-ups, smooth after every step, centres disjoint within each step
    (order irrelevant), every cone on one side of the tie hyperplane, invariant under the stabiliser of (12) in S4 and
    b <-> c, and the face w_a = 0 equal to the edge fan. The first attempt (step (3) on the square edges only) failed
    the tie-hyperplane criterion; that failure is kept as a test as well."""
    rep = pr.octahedral_resolution(random_orders=10)
    assert (rep["cones"], rep["rays"]) == (28, 17)
    assert rep["ordinary_blowups"] and rep["smooth_after_every_step"]
    assert rep["centres_disjoint_within_steps"] and rep["random_orders_agree"]
    assert rep["refines_tie_hyperplane"] and all(rep["symmetries"].values()) and rep["edge_face_is_edge_fan"]
    assert len(rep["z_coordinate_rays"]) == 9
    first = pr.octahedral_resolution(pr.OCTAHEDRAL_STEPS_EDGES_ONLY, random_orders=0)
    assert first["smooth_after_every_step"] and not first["refines_tie_hyperplane"]
    assert not pr.cusp_fan_report([v for s in pr.OCTAHEDRAL_STEPS_EDGES_ONLY for v in s])["strict_transform_resolved"]
    assert pr.cusp_fan_report([v for s in pr.OCTAHEDRAL_STEPS for v in s])["strict_transform_resolved"]
