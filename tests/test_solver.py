import json
from math import pi

import numpy as np
import pytest

from geocusp import solver
from geocusp.solver import Weight


def test_double_pole_tends_to_sinc():
    for p in (0., .3, -.6, .85):
        fine, finer = solver.double_pole(p, .004), solver.double_pole(p, .002)
        np.testing.assert_allclose(2*finer-fine, 4*solver.sinc(p), rtol=0, atol=2e-4)
    # mpmath reference values from examples/mellin_functional.py
    np.testing.assert_allclose(solver.double_pole(0., .01), 4.02185407684, rtol=0, atol=1e-10)
    np.testing.assert_allclose(solver.double_pole(.85, .003), 0.686852694195, rtol=0, atol=1e-10)


def test_box_single_pole_in_ratio():
    slope = (solver.double_pole(0., .004, 3.)-solver.double_pole(0., .004))/(-.004)
    np.testing.assert_allclose(slope, -2*np.log(3), rtol=0, atol=.02)


@pytest.mark.parametrize("weight", [
    Weight((-1.,)),
    Weight((pi**2, 0., 1.)),
    Weight((.5, 1.2, -.7, .3, .1), 2., -.6),
    Weight((0.,), 1., .85),
])
def test_three_functionals_agree(weight):
    exact = solver.closed_mean(weight)
    np.testing.assert_allclose(solver.circle_mean(weight), exact, rtol=0, atol=1e-10)
    for radius in (.7, 1.3):
        np.testing.assert_allclose(solver.cycle_period(weight, radius), exact, rtol=0, atol=1e-6)
    extrapolated = 2*solver.lorentzian(weight, .002)-solver.lorentzian(weight, .004)
    np.testing.assert_allclose(extrapolated, exact, rtol=0, atol=2e-3*max(1, abs(exact)))


def test_cycle_period_detects_a_wrong_cycle(monkeypatch):
    real = solver.lifted_cycle

    def broken(alpha, phi, theta, radius):
        a, u, v = real(alpha, phi, theta, radius)
        return a, u, v*u/np.conj(u)

    monkeypatch.setattr(solver, "lifted_cycle", broken)
    assert abs(solver.cycle_period(Weight((1.,)))-1) > .1


def test_known_cusp_coefficients():
    first = solver.solve_functional(Weight((-1.,)), loop_order=1)
    second = solver.solve_functional(Weight((pi**2, 0., 1.)), loop_order=2)
    assert first["agree"] and second["agree"]
    assert first["matches_reference"] and second["matches_reference"]
    np.testing.assert_allclose([first["gamma"], second["gamma"]], [4, -4*pi**2/3])


def test_cd_weight_matches_closed_form():
    for z in (.35+.8j, -.65+.4j, 2+0j, 1+1e-5j, -1.5-.35j, 1j):
        np.testing.assert_allclose(solver.cd_weight(z), pi**2+np.log(z)**2, rtol=0, atol=1e-10)
    with pytest.raises(ValueError):
        solver.cd_weight(0)


def test_rim_collisions_and_grouped_period():
    upper, lower = solver.collision_points()
    for point, expected in ((upper, -6.052350324174+6.052350324174j),
                            (lower, 3.045968993180-3.045968993180j)):
        result = solver.rim_slice(point["t"], point["lam"], point["s"])
        assert result["regime"] == "collision" and result["single_periods"] is None
        np.testing.assert_allclose(complex(*result["roots"][0]), point["K"], rtol=0, atol=1e-5)
        np.testing.assert_allclose(complex(*result["paired_period"]), expected, rtol=0, atol=1e-8)

    band = solver.rim_slice(1., 470., .27)
    assert band["regime"] == "one-meridian" and band["inside"] == 1
    singles = [complex(*value) for value in band["single_periods"]]
    np.testing.assert_allclose(sum(singles), complex(*band["paired_period"]), rtol=1e-8, atol=1e-14)


def test_bad_input_is_rejected():
    with pytest.raises(ValueError):
        Weight((1.,), 1., 1.2)
    with pytest.raises(ValueError):
        solver.double_pole(.3, 0.)
    with pytest.raises(ValueError):
        solver.rim_slice(1., -5., .3)
    with pytest.raises(SystemExit):
        solver.main(["functional", "--exponent", "2"])


def test_edge_chain_equals_the_circle_mean_on_the_segment_and_vanishes_off_it():
    weight = Weight((.5, 0., 1.), 2., -.6)
    exact = solver.closed_mean(weight)
    inside = solver.edge_chain(weight, cusp=2, edge="next", position=.4)
    assert inside["agree"] and inside["on_segment"]
    assert inside["edge_chain"] == pytest.approx(exact, abs=1e-6)
    assert inside["constant_weight"] == pytest.approx(1, abs=1e-7)
    outside = solver.edge_chain(weight, cusp=3, edge="prev", position=1.5, region="+-")
    assert outside["agree"] and not outside["on_segment"]
    assert abs(outside["edge_chain"]) < 1e-6
    assert max(abs(k) for k in inside["sheets"]+outside["sheets"]) <= 2


def test_functional_solver_includes_the_edge_chain():
    result = solver.solve_functional(Weight((pi**2, 0., 1.)), loop_order=2, edge=True)
    assert result["agree"] and result["matches_reference"]
    assert result["edge_chain"] == pytest.approx(2*pi**2/3, abs=1e-6)


def test_two_loop_weight_gives_the_three_loop_coefficient():
    result = solver.solve_two_loop(edge=False)
    assert result["agree"] and result["matches_reference"]
    assert result["circle_mean"] == pytest.approx(-11*pi**4/15, abs=1e-9)
    assert result["value_at_z_minus_one"] == pytest.approx(11*pi**4/45, abs=1e-9)
    assert result["gamma"] == pytest.approx(44*pi**4/45, abs=1e-8)


def test_contour_survey_reports_the_feynman_side():
    result = solver.contour_survey(points=1500, seed=1)
    assert result["feynman_side_of_every_cone"] and result["zeros_only_on_edges"]
    assert result["max_excursion"] < .01


def test_new_bad_input_is_rejected():
    weight = Weight((1.,))
    for kwargs in ({"cusp": 5}, {"edge": "left"}, {"region": "++"}, {"position": 1}):
        with pytest.raises(ValueError):
            solver.edge_chain(weight, **kwargs)
    with pytest.raises(ValueError):
        solver.contour_survey(points=10)


def test_command_line_prints_json(capsys):
    solver.main(["functional", "--logs", "-1", "--loop-order", "1"])
    first = json.loads(capsys.readouterr().out)
    assert first["agree"] and first["gamma"] == pytest.approx(4)
    solver.main(["cd", "0.35+0.8j"])
    assert json.loads(capsys.readouterr().out)["error"] < 1e-10
    solver.main(["rim", "--t", "1", "--lam", "470", "--s", "0.27"])
    assert json.loads(capsys.readouterr().out)["regime"] == "one-meridian"
    assert "edge_chain" in first
    solver.main(["edge", "--logs", "0", "--amplitude", "1", "--exponent", "0.3", "--position", "0.6"])
    edge = json.loads(capsys.readouterr().out)
    assert edge["agree"] and edge["edge_chain"] == pytest.approx(float(np.sinc(.3)), abs=1e-6)
    solver.main(["two-loop", "--no-edge"])
    assert json.loads(capsys.readouterr().out)["matches_reference"]
    solver.main(["contour", "--points", "800"])
    assert json.loads(capsys.readouterr().out)["feynman_side_of_every_cone"]


def test_desktop_window_computes_and_redraws():
    tk = pytest.importorskip("tkinter")
    from geocusp.solver_gui import SolverApp
    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("no display")
    root.withdraw()
    try:
        app = SolverApp(root)
        root.update()
        assert app.results["functional"]["matches_reference"]
        app.preset(-1, 0, 0, 1)
        assert app.results["functional"]["gamma"] == pytest.approx(4)
        app.preset(0, 0, 1, 2)
        app.f["p"].set(.5)
        root.update()
        app.update_functional()
        assert app.results["functional"]["closed_mean"] == pytest.approx(2/pi)
        app.to_circle()
        app.update_cd()
        assert app.results["cd"]["modulus"] == pytest.approx(1) and app.results["cd"]["error"] < 1e-10
        app.across_cut()
        app.update_cd()
        assert app.results["cd"]["value"][1]*app.z["im"].get() < 0 or app.results["cd"]["error"] < 1e-8
        app.update_edge()
        assert app.results["edge"]["agree"] and app.results["edge"]["on_segment"]
        assert app.results["edge"]["edge_chain"] == pytest.approx(2/pi, abs=1e-6)
        app.e["position"].set(1.5, notify=False)
        app.e_region.set("-+")
        app.e["cusp"].set(4, notify=False)
        app.update_edge()
        assert app.results["edge"]["agree"] and abs(app.results["edge"]["edge_chain"]) < 1e-6
        app.e["position"].set(1.0, notify=False)      # a cusp: stepped off automatically
        app.update_edge()
        assert app.results["edge"]["agree"]
        app.jump(solver.collision_points()[0])
        assert app.results["rim"]["regime"] == "collision"
        app.jump({"t": 1., "lam": 470., "s": .27})
        assert app.results["rim"]["regime"] == "one-meridian"
        app.r["lam"].set(1300.)
        app.update_rim()
        assert app.results["rim"]["regime"] == "outside"
        root.update()
        app.k_region.set("+-")
        app.contour_phase()
        assert app.results["phase"]["all_conditions"] and app.results["phase"]["bound_minus_2pi"] < 0.6
        app.k_region.set("--")
        app.contour_phase()                            # refused: reported, not raised
        assert "Solver error" in app.k_verdict.cget("text")
        root.update()
    finally:
        root.destroy()


def test_contour_survey_reports_the_phase_range_in_a_timelike_region():
    result = solver.contour_survey(points=1200, seed=2, region="+-")
    assert result["feynman_side_of_every_cone"] and result["zeros_only_on_edges"]
    low, high = result["arg_z_over_pi_contour"]
    assert -1.1 <= low and high <= 2.1
    assert result["phase_within_proved_bound"] and result["corner_ratio_within_bound"]
    assert result["certificate_passes"]


def test_contour_certificate_lists_every_condition():
    for region in solver.REGIONS:
        result = solver.contour_certificate(region)
        assert result["all"] and result["failed"] == []
        assert {"Q1_corner_excluded", "Q3_corner_excluded_far", "Q4_outer_zone"} <= set(result["conditions"])
    with pytest.raises(ValueError):
        solver.contour_certificate("++")


def test_convergence_threshold_is_the_regulator():
    inside = solver.convergence_threshold(.2, .1)
    outside = solver.convergence_threshold(.2, .3)
    assert inside["converges"] and inside["growth"][1] < inside["growth"][0]
    assert not outside["converges"] and outside["growth"][1] > outside["growth"][0]
    with pytest.raises(ValueError):
        solver.convergence_threshold(.7, .1)


def test_new_subcommands_print_json(capsys):
    solver.main(["certificate", "--region=-+"])
    assert '"all": true' in capsys.readouterr().out
    solver.main(["threshold", "--eta", "0.2", "--sigma", "0.3"])
    assert '"converges": false' in capsys.readouterr().out


# ---- position-space derivation ----------------------------------------------
def test_cusp_term_tends_to_the_circle_mean():
    weight = solver.Weight((pi**2, 0, 1))
    coarse, fine = solver.cusp_term(weight, .1), solver.cusp_term(weight, .025)
    for r in (coarse, fine):
        assert r["formulas_agree"]
        assert 9 < r["difference_from_mean_over_eta"] < 12
    assert abs(fine["path_between_lips"][0] - fine["circle_mean"]) < abs(coarse["path_between_lips"][0] - coarse["circle_mean"])


def test_cusp_term_for_a_power_has_the_closed_form():
    r = solver.cusp_term(solver.Weight((0.,), 1., .3), .1)
    assert r["path_between_lips"][0] == pytest.approx(r["closed_form"][0], rel=1e-5)
    with pytest.raises(ValueError):
        solver.cusp_term(solver.Weight((1.,)), .7)


def test_edge_piece_report():
    r = solver.edge_piece_report(.3, .1, 2.5)
    assert r["two_pieces_equal_box"]
    assert r["two_pieces"] == pytest.approx(r["box"], rel=1e-8)
    assert abs(r["eta_times_remainder"]) < 1
    assert r["near_end"] == pytest.approx(r["per_end_limit"], rel=.4)
    for bad in ((0., .1, 1.), (.1, .1, 1.), (.3, .1, -1.), (.95, .1, 1.)):
        with pytest.raises(ValueError):
            solver.edge_piece_report(*bad)


@pytest.mark.parametrize("region,inside,outside", [("--", .4, 1.5), ("-+", 1.5, 2.6), ("+-", .8, 1.5)])
def test_slab_scan(region, inside, outside):
    rows = solver.slab_scan(solver.Weight((pi**2, 0, 1)), region, positions=(inside, outside))
    assert all(r["agree"] for r in rows)
    assert not rows[0]["vanishes"] and rows[0]["keyholes_around"]
    assert rows[1]["vanishes"] and rows[1]["keyholes_around"] == []


def test_interval_cover_from_the_solver():
    r = solver.interval_cover("--", 1.0, 1.05, 25)
    assert r["all"] and r["failed_count"] == 0
    with pytest.raises(ValueError):
        solver.interval_cover("--", 1.2, 1.0, 10)


def test_position_space_subcommands_print_json(capsys):
    solver.main(["edge-piece", "--exponent", "0.3", "--eta", "0.1"])
    assert '"two_pieces_equal_box": true' in capsys.readouterr().out
    solver.main(["interval", "--low", "1.0", "--high", "1.02", "--boxes", "10"])
    assert '"all": true' in capsys.readouterr().out


@pytest.mark.parametrize("p", [-0.85, -0.7, 0.9, 0.97])
def test_cusp_term_keeps_its_accuracy_near_the_convergence_boundary(p):
    r = solver.cusp_term(solver.Weight((0.,), 1., p), .1)
    closed = r["closed_form"][0]
    assert abs(r["path_between_lips"][0] - closed) < 1e-5
    assert abs(r["lorentzian_product"][0] - closed) < 5e-5
    assert r["formulas_agree"]


@pytest.mark.parametrize("p", [-0.9, -0.95, -0.885])
def test_cusp_term_refuses_a_divergent_or_marginal_power(p):
    with pytest.raises(ValueError):
        solver.cusp_term(solver.Weight((0.,), 1., p), .1)


def test_phase_bound_command():
    out = solver.phase_bound_report("+-", 1.1)
    assert out["all_conditions"] and not out["failed"]
    assert 0 < out["bound_minus_2pi"] < np.pi - 0.3
    assert out["bound_minus_2pi"] == max(out["by_zone"].values())
    cover = solver.phase_bound_report("-+", 1.1, 2.2, 2.2025, 10)
    assert cover["all"] and cover["failed_count"] == 0 and 0 < cover["bound_upper"] < 0.6
    for bad in (dict(region="--"), dict(region="+-", low=1.0), dict(region="+-", low=2.0, high=1.0)):
        with pytest.raises(ValueError):
            solver.phase_bound_report(**bad)


def test_box_three_ways_command_at_small_eta():
    for timelike in (False, True):
        out = solver.box_three_ways(0.2, 1e-3, 2.5, timelike)
        assert out["largest_difference"] < 1e-9
        assert abs(out["feynman_parameters"][0] - out["limit_eta_to_0"]) < 0.01
    for bad in (dict(eta=0.0), dict(p=0.4, eta=0.2), dict(ratio=-1.0)):
        with pytest.raises(ValueError):
            solver.box_three_ways(**bad)


def test_uniform_command_over_twenty_four_decades():
    """Theorem U: the ratio stays bounded from |s/t| = 1e-12 to 1e12 in all three regions."""
    for region, ceiling in (("--", 2.5), ("+-", 7.0), ("-+", 7.0)):
        out = solver.uniformity(0.15, 1e-3, region)
        assert len(out["rows"]) == 7 and out["largest_ratio"] < ceiling
        assert out["reflection_defect"] < 1e-12
    out = solver.uniformity(-0.1 + 1.5j, 0.1, "-+", (-6, 0, 6))
    assert out["largest_ratio"] < 7.0 and out["p"] == [-0.1, 1.5]
    for bad in (dict(eta=0.6), dict(p=0.45, eta=0.1), dict(region="++"), dict(decades=())):
        with pytest.raises(ValueError):
            solver.uniformity(**bad)


def test_equivalence_command_puts_both_cycles_on_the_line_of_log_z():
    """GATE_6_GLOBAL: the geometric period is the same along any path between the lips of z = -1,
    and the regulated Lorentzian functional tends to it at the rate eta (1 + |log(s/t)|)."""
    out = solver.global_equivalence(solver.Weight((pi ** 2, 0.0, 1.0)), ratio=0.376, etas=(0.1, 0.01, 0.001))
    assert abs(out["circle_mean"] - 2 * pi ** 2 / 3) < 1e-12 and out["path_spread"] < 1e-15
    assert abs(out["geometric_period"][0] - 2 * pi ** 2 / 3) < 1e-6
    differences = [row["difference"] for row in out["lorentzian"]]
    assert differences[0] > differences[1] > differences[2] and differences[2] < 5e-3
    assert all(row["difference_over_bound_shape"] < 3 for row in out["lorentzian"])
    assert out["tends_to_the_geometric_period"]
    power = solver.global_equivalence(solver.Weight((0.0,), 1.0, 0.3), ratio=2.0, etas=(0.01,))
    assert abs(power["circle_mean"] - np.sin(0.3 * pi) / (0.3 * pi)) < 1e-12 and power["path_spread"] < 1e-15
    assert power["lorentzian"][0]["difference"] < 0.05
    for bad in (dict(ratio=-1.0), dict(etas=(0.6,)), dict(etas=())):
        with pytest.raises(ValueError):
            solver.global_equivalence(solver.Weight((1.0,)), **bad)


def test_direct_command_integrates_over_the_contour():
    """A small run: 640 lines of the certified contour against the Mellin-Barnes value."""
    out = solver.direct_contour_integral(0.0, 0.45, 64, 2, seed=3)
    assert out["certificate"] and out["lines"] == 640
    assert out["relative_difference"] < 0.15 and abs(out["exact"][0] - 2.850891) < 1e-6
    for bad in (dict(eta=0.7), dict(p=0.5, eta=0.45), dict(lines=0), dict(replicates=1), dict(angle=4.0)):
        with pytest.raises(ValueError):
            solver.direct_contour_integral(**bad)


def test_convergence_condition_command():
    # powers z^p: exponents 1 + sigma on cusps 1, 3 and 1 - sigma on 2, 4; eta = 0.1
    spacelike = lambda sigma, region="--": solver.convergence_condition(
        (1 + sigma, 1 - sigma, 1 + sigma, 1 - sigma), 0.1, region)["converges"]
    assert spacelike(0.39) and not spacelike(0.41) and spacelike(-0.39) and not spacelike(-0.41)
    # t timelike: the pair (2, 4) with 1 + |sigma| does not meet at infinity, range up to 1 - 2 eta
    assert spacelike(-0.79, "-+") and not spacelike(-0.81, "-+") and not spacelike(0.41, "-+")
    assert spacelike(0.79, "+-") and not spacelike(0.81, "+-") and not spacelike(-0.41, "+-")
    with pytest.raises(ValueError):
        solver.convergence_condition((1, 1, 1, 2.5), 0.1)


def test_holomorphy_command_on_the_two_loop_weight():
    out = solver.exact_expansion_at_minus_one()
    for lip in ("upper", "lower"):
        assert out["F2"][lip]["holomorphic"] and out["F2"][lip]["conditions"] == 3
        assert out["F2"][lip]["value_numeric"] == pytest.approx(11 * np.pi**4 / 2880)
    with pytest.raises(ValueError):
        solver.exact_expansion_at_minus_one("/nonexistent-directory")


def test_command_line_for_the_chain_results(capsys):
    """The commands for the newer chain-level results print their checks: Lemma P (lift), weights with branches,
    the Baikov basis (dimension 3 and the double pole), and the margins of Lemmas H5'' and S'."""
    solver.main(["lift"])
    lift = json.loads(capsys.readouterr().out)
    assert lift["jacobian"] < 1e-20 and lift["corner2_on_segments"] < 1e-25 and lift["corner2_alpha_spread"] > 1e-6
    solver.main(["branches", "--points", "6", "--exponents", "0.3", "0.25+0.3j"])
    branches = json.loads(capsys.readouterr().out)
    ratios = [complex(v) for v in branches["lorentzian"].values()]
    assert ratios and all(abs(r - 1) < 1e-9 for r in ratios)
    solver.main(["basis", "--fast"])
    basis = json.loads(capsys.readouterr().out)
    assert basis["dimension (critical points, generic exponents)"] == 3
    assert abs(complex(basis["double pole / (4 pi^2 M[z^q] / (S T)), extrapolated"]) - 1) < 1e-6
    solver.main(["margins", "--lines", "4"])
    margins = json.loads(capsys.readouterr().out)
    assert margins["Lemma S': largest finite ratio (pre-registered bound 10)"] <= 10
