"""The computations behind the desktop window's pages. Each returns plain data (numbers, strings, lists, dicts), so it
can run in a separate process. Nothing here imports tkinter."""
from __future__ import annotations

import math
import os

import numpy as np


def plain(value):
    if isinstance(value, dict):
        return {str(k): plain(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [plain(v) for v in value]
    if isinstance(value, (complex, np.complexfloating)):
        return [float(value.real), float(value.imag)]
    if isinstance(value, (np.floating, np.integer, np.bool_)):
        return value.item()
    if isinstance(value, np.ndarray):
        return plain(value.tolist())
    if hasattr(value, "__float__") and not isinstance(value, (int, float, bool, str)):
        try:
            return float(value)
        except (TypeError, ValueError):
            return str(value)
    return value


def ping(x=1):
    return {"x": x, "pid": os.getpid()}


def pole_rule(poles, beta: float, psi: float) -> dict:
    from ..render.mpl import compute_rule

    rows = compute_rule([complex(*p) if isinstance(p, (list, tuple)) else complex(p) for p in poles], beta, psi)
    return plain({"beta": beta, "psi": psi, "rows": rows})


def box_three_ways(p: float, eta: float, ratio: float, timelike: bool) -> dict:
    from .. import solver

    return plain(solver.box_three_ways(p, eta, ratio, timelike))


def eta_scan(p, ratio: float, timelike: bool, etas) -> dict:
    from .. import lorentzian_edges as le

    p = complex(*p) if isinstance(p, (list, tuple)) else complex(p)
    theta = math.pi if timelike else 0.0
    values = [complex(le.box_continued(p, e, ratio, theta)) for e in etas]
    limit = 4 * (np.sin(np.pi * p) / (np.pi * p) if p != 0 else 1.0)
    return plain({"p": p, "ratio": ratio, "timelike": timelike, "etas": list(etas), "values": values,
                  "limit": complex(limit)})


def uniformity(p, eta: float, region: str, decades) -> dict:
    from .. import solver

    p = complex(*p) if isinstance(p, (list, tuple)) else complex(p)
    return plain(solver.uniformity(p, eta, region, tuple(decades)))


def single_pole(p: float, T: float, eta: float) -> dict:
    from .. import solver

    return plain(solver.single_pole(p, T, eta))


def mass_scan(p: float, S: float, T: float, m2s, n: int) -> dict:
    from ..coulomb import regulator_exchange

    rows = []
    for m2 in m2s:
        out = regulator_exchange(p, m2, S, T, n)
        rows.append({"M2": m2, "Q": complex(out["Q"]), "S": complex(out["S"]), "ratio": float(out["ratio"]),
                     "converged": bool(out["converged"])})
    return plain({"p": p, "S": S, "T": T, "rows": rows})


def timelike_scan(T: float, m2: float, nus, rays: int, steps: int) -> dict:
    from ..contour_homology import timelike_chord_coincidences

    counts = [int(timelike_chord_coincidences(T, nu, m2, rays, steps)) for nu in nus]
    threshold = math.sqrt(m2 / (T * (1 - T) + m2)) if m2 > 0 else 0.0
    return {"T": T, "M2": m2, "nus": list(nus), "counts": counts, "nu_star": threshold}


EDGE_KINDS = {"edge, (1,1,2) only": "FAN_112", "edge, symmetric (7 rays)": "FAN_SYMMETRIC"}


def fan_report(kind: str) -> dict:
    from .. import pinch_regions as pr
    from ..render.scenes import fan_cones

    if kind in EDGE_KINDS:
        report = plain(pr.fan_report())
        cones = getattr(pr, EDGE_KINDS[kind])
        rays = sorted({v for c in cones for v in c})
        table = [{"ray": list(v), "tie": v[2] - v[0] - v[1], "pole_order": 1 - max(0, v[0] + v[1] - v[2]),
                  "z_coordinate": v[2] == v[0] + v[1] and sum(v) > 1, "fixed_by_real_structure": v[0] == v[1]}
                 for v in rays]
        return {"kind": kind, "dimension": 3, "report": report, "rays": table, "cones": [list(map(list, c)) for c in cones]}
    if kind in ("global", "first-attempt"):
        steps = pr.OCTAHEDRAL_STEPS if kind == "global" else pr.OCTAHEDRAL_STEPS_EDGES_ONLY
        report = plain(pr.octahedral_resolution(steps, random_orders=5))
        report["normal_crossings_check"] = plain(pr.cusp_fan_report([v for s in steps for v in s]))
    else:
        order = pr.CUSP_RAYS_FIXED_FIRST if kind == "cusp-13" else pr.CUSP_RAYS_PAIRS_FIRST
        report = plain(pr.cusp_fan_report(order))
    cones = fan_cones(kind)
    rays = sorted({v for c in cones for v in c})
    table = [{"ray": list(v), "tie": v[0] + v[3] - v[1] - v[2], "pole_order": 1 - max(0, v[1] + v[2] - v[0] - v[3]),
              "z_coordinate": v[0] + v[3] == v[1] + v[2] and sum(v) > 1, "fixed_by_real_structure": v[1] == v[2]}
             for v in rays]
    crossing = sum(1 for c in cones if min(v[0] + v[3] - v[1] - v[2] for v in c) < 0 < max(v[0] + v[3] - v[1] - v[2]
                                                                                            for v in c))
    return {"kind": kind, "dimension": 4, "report": report, "rays": table, "crossing_cones": crossing,
            "cones": [list(map(list, c)) for c in cones]}


def lemma_n() -> dict:
    from .. import pinch_regions as pr

    return plain(pr.null_line_blowups())


def junctions() -> dict:
    from .. import pinch_regions as pr

    return plain(pr.line_junctions())


def torus_degrees(n: int, R: float, region: str, angle: float) -> dict:
    from .. import twisted_cycle as tc

    return plain(tc.torus_degrees(n, R, region, angle))


def example36(n: int, R: float, region: str, angle: float) -> dict:
    from .. import twisted_cycle as tc

    return plain(tc.example36_orientation(n, R, region, angle))


def lifted_periods(ps, n: int, nxi: int, R: float, region: str, angle: float) -> dict:
    from .. import twisted_cycle as tc

    ps = [complex(*p) if isinstance(p, (list, tuple)) else complex(p) for p in ps]
    return plain(tc.near_end_lifted_periods(tuple(ps), n, nxi, R, region, angle))


def far_end(corner: int, points: int) -> dict:
    from .. import twisted_cycle as tc

    return plain(tc.far_end_chart_dictionary(corner, sizes=(1e-4, 1e-6), points=points))


def far_lifted_periods(corner: int, ps, n: int) -> dict:
    from .. import twisted_cycle as tc

    ps = [complex(*p) if isinstance(p, (list, tuple)) else complex(p) for p in ps]
    return plain(tc.far_end_lifted_periods(corner, tuple(ps), n=n, nxi=2 * n))


def segment_lift(eta: float, T: float) -> dict:
    from .. import twisted_cycle as tc

    return plain(tc.transverse_segment_checks(T=T, eta=eta))


def boundary() -> dict:
    from .. import singular_checks

    try:
        return plain(singular_checks.boundary_report())
    except FileNotFoundError as error:
        return {"error": str(error)}


def twisted_basis(q: float) -> dict:
    import sympy as sp

    from .. import twisted_basis as tb

    beta = [sp.Rational(-83, 89), sp.Rational(29, 89), sp.Rational(-27, 89), sp.Rational(76, 89)]
    return plain({"dimension (critical points)": tb.critical_point_count(sp.Rational(-49, 100), beta),
                  "double pole ratio (1 = 4 M[z^q])": tb.double_pole_ratio(q, etas=("4e-3", "2e-3", "1e-3"))})


def tool_status() -> dict:
    from ..render import tools

    return {"tools": [t.to_dict() | {"shown_path": t.shown_path()} for t in tools.tool_status()],
            "packages": tools.package_status()}
